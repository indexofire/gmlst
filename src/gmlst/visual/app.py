"""Flask application and JSON API for the local MST visualization web app."""

from __future__ import annotations

import logging
import secrets
from pathlib import Path
from typing import Any
from urllib.parse import urlparse

from flask import Flask, current_app, jsonify, render_template, request
from werkzeug.exceptions import HTTPException, RequestEntityTooLarge

from gmlst.visual.api_routes import api_bp

_WELL_KNOWN_PREFIX = "/.well-known/"
# 10k x 3k profile tables are ~150 MB of text.
_MAX_CONTENT_LENGTH = 512 * 1024 * 1024
_LOOPBACK_HOSTS = frozenset({"127.0.0.1", "localhost", "::1"})
_STATE_CHANGING_METHODS = frozenset({"POST", "PUT", "DELETE", "PATCH"})


class _QuietNotFoundFilter(logging.Filter):
    """Suppress Werkzeug request logs for well-known browser probes and 404s."""

    def filter(self, record: logging.LogRecord) -> bool:
        """Keep the log line only when it is not a well-known probe request."""
        return _WELL_KNOWN_PREFIX not in record.getMessage()


def _json_http_error(exc: HTTPException) -> tuple[Any, int]:
    """Render HTTP-level errors (404/405/413/...) as JSON instead of HTML."""
    return jsonify({"error": exc.description or exc.name}), exc.code or 500


def _json_unexpected_error(exc: Exception) -> tuple[Any, int]:
    """Render uncaught exceptions as JSON 500 instead of Werkzeug HTML."""
    if isinstance(exc, HTTPException):
        return _json_http_error(exc)
    current_app.logger.exception("Unhandled error in visual web app")
    return jsonify({"error": "Internal server error"}), 500


def _reject_oversized_bodies() -> None:
    """Reject bodies above MAX_CONTENT_LENGTH before any view reads them.

    Werkzeug raises 413 lazily when the body stream is first read, which
    would surface inside the routes' JSON-body parsing as a 400/500;
    checking Content-Length up front keeps oversized requests an
    HTTP-level 413 rendered as JSON by the app-wide error handler.
    """
    max_length = current_app.config["MAX_CONTENT_LENGTH"]
    content_length = request.content_length
    if max_length is None or content_length is None:
        return None
    if content_length > max_length:
        raise RequestEntityTooLarge()
    return None


def _extract_hostname(host: str) -> str:
    """Extract the lowercase hostname from an HTTP ``Host`` header value."""
    if not host or "@" in host:
        return ""
    try:
        parsed = urlparse(f"//{host}")
        _ = parsed.port
    except ValueError:
        return ""
    if parsed.netloc != host:
        return ""
    return (parsed.hostname or "").lower()


def _normalize_origin(url: str, *, allow_path: bool = False) -> str | None:
    """Return lowercased ``scheme://netloc`` for *url*, or ``None`` if malformed."""
    try:
        parsed = urlparse(url)
    except ValueError:
        return None
    if not parsed.scheme or not parsed.netloc:
        return None
    if not allow_path and (
        parsed.path not in ("", "/") or parsed.params or parsed.query or parsed.fragment
    ):
        return None
    return f"{parsed.scheme.lower()}://{parsed.netloc.lower()}"


def _enforce_same_origin() -> tuple[Any, int] | None:
    host = request.host
    host_name = _extract_hostname(host)
    enforce_host = bool(
        current_app.config.get("GMLST_VISUAL_ENFORCE_HOST_ALLOWLIST", False)
    )
    if host_name not in _LOOPBACK_HOSTS:
        if enforce_host:
            return jsonify({"error": "Host header is not allowed"}), 403
        if request.method in _STATE_CHANGING_METHODS:
            # Non-loopback binding: require exact Origin match against
            # the actual request Host (still better than no check).
            current_app.logger.warning(
                "Request to non-loopback host %r — CSRF check relies on Host "
                "header trust",
                host.lower(),
            )
    if request.method not in _STATE_CHANGING_METHODS:
        return None
    origin = request.headers.get("Origin")
    referer = request.headers.get("Referer")
    host_url = _normalize_origin(request.host_url)
    if origin is not None and (
        host_url is None or _normalize_origin(origin) != host_url
    ):
        return jsonify({"error": "Cross-origin requests are not allowed"}), 403
    if (
        origin is None
        and referer is not None
        and (
            host_url is None or _normalize_origin(referer, allow_path=True) != host_url
        )
    ):
        return jsonify({"error": "Cross-origin requests are not allowed"}), 403
    return None


def _set_security_headers(response: Any) -> Any:
    response.headers["Content-Security-Policy"] = (
        "default-src 'self'; "
        "script-src 'self'; "
        "style-src 'self' 'unsafe-inline'; "
        "img-src 'self' data:; "
        "connect-src 'self'"
    )
    response.headers["X-Frame-Options"] = "DENY"
    response.headers["X-Content-Type-Options"] = "nosniff"
    response.headers["Referrer-Policy"] = "same-origin"
    return response


def create_visual_app(
    *,
    title: str,
    enforce_host_allowlist: bool = False,
) -> Flask:
    """Create the visualization Flask app serving the Vue UI and JSON API.

    Installs same-origin protection for state-changing requests, optional
    loopback ``Host`` allowlist enforcement on all requests (for DNS-rebinding
    defense when bound to loopback), security headers, a 512 MB upload cap,
    and the /api/* routes from :mod:`gmlst.visual.api_routes`.
    """
    web_root = Path(__file__).resolve().parents[1] / "web"
    app = Flask(
        "gmlst_visual",
        template_folder=str(web_root / "templates"),
        static_folder=str(web_root / "static"),
        static_url_path="/static",
    )
    app.config["GMLST_VISUAL_TITLE"] = title
    app.config["GMLST_VISUAL_ENFORCE_HOST_ALLOWLIST"] = enforce_host_allowlist
    app.config["MAX_CONTENT_LENGTH"] = _MAX_CONTENT_LENGTH
    app.config["SECRET_KEY"] = secrets.token_urlsafe(32)

    werkzeug_logger = logging.getLogger("werkzeug")
    if not any(isinstance(f, _QuietNotFoundFilter) for f in werkzeug_logger.filters):
        werkzeug_logger.addFilter(_QuietNotFoundFilter())

    app.register_error_handler(HTTPException, _json_http_error)
    app.register_error_handler(Exception, _json_unexpected_error)
    app.before_request(_reject_oversized_bodies)
    app.before_request(_enforce_same_origin)
    app.after_request(_set_security_headers)

    @app.get("/")
    def index() -> str:
        """Serve the single-page visualization UI."""
        return render_template(
            "visual/index.html",
            title=app.config["GMLST_VISUAL_TITLE"],
        )

    @app.route("/.well-known/<path:subpath>")
    def well_known_catch(subpath: str) -> tuple[str, int]:
        """Swallow browser well-known probes with an empty 204 response."""
        return "", 204

    @app.get("/health")
    def health() -> tuple[dict[str, str], int]:
        """Liveness endpoint returning ``{"status": "ok"}``."""
        return {"status": "ok"}, 200

    app.register_blueprint(api_bp)

    return app
