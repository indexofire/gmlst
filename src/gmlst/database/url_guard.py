"""URL validation guard to prevent SSRF attacks.

Blocks requests to private, loopback, link-local, and other non-public networks.

The guard is applied at the HTTP chokepoints in :mod:`gmlst.database.download`
(``fetch_json`` and ``download_file*``) so every URL that originates from an
external API response (e.g. BIGSdb JSON) is validated before any network
access happens.

Known limitations (accepted for a local CLI tool):

- External download tools (aria2c/curl/wget) follow HTTP redirects without
  re-validation; only the initial URL is guarded on those paths. The Python
  ``requests`` backend validates every redirect hop via a session hook.
- The guard resolves the hostname once via ``getaddrinfo`` and the HTTP
  client resolves it again independently, so a DNS-rebinding attacker who
  controls the provider's DNS could bypass the check. This requires a
  compromised public DNS setup and is considered out of scope here.

The check can be bypassed globally by setting the environment variable
``GMLST_ALLOW_PRIVATE_URLS=1`` (or ``true``/``yes``/``on``). This is intended
for the documented ``GMLST_PRIVATE_BIGSDB_URL`` use case (e.g. a local
BIGSdb instance on ``http://127.0.0.1:9000``). When bypassed, a warning is
logged so the security boundary remains explicit.
"""

from __future__ import annotations

import ipaddress
import logging
import os
import socket
import threading
import time
import weakref
from collections import OrderedDict
from urllib.parse import urlparse, urlunparse

logger = logging.getLogger(__name__)

_DNS_CACHE_TTL_SECONDS = 60.0
_DNS_CACHE_MAX_ENTRIES = 512
_DNS_CACHE_LOCK = threading.Lock()
_REAL_GETADDRINFO = socket.getaddrinfo

_DnsCacheKey = tuple[int, str]
_DnsCacheEntry = tuple[float, tuple[str, ...], weakref.ref[object] | None]
_DNS_CACHE: OrderedDict[_DnsCacheKey, _DnsCacheEntry] = OrderedDict()


def clear_dns_cache() -> None:
    """Clear the short-TTL DNS resolution cache."""
    with _DNS_CACHE_LOCK:
        _DNS_CACHE.clear()


class UrlGuardError(ValueError):
    """Raised when a URL points to a blocked (non-public) destination."""


# Read once at import time. Treating the value as immutable makes the
# security boundary predictable: a process must be restarted (or the env
# var set before launch) to bypass the guard.
_ALLOW_PRIVATE: bool = os.environ.get("GMLST_ALLOW_PRIVATE_URLS", "").lower() in (
    "1",
    "true",
    "yes",
    "on",
)


def _is_blocked_ip(ip: str) -> bool:
    """Return True if *ip* is in a non-public range.

    Blocks any non-global address — including RFC 1918 private networks,
    RFC 6598 shared/CGNAT space (``100.64.0.0/10``), loopback, link-local
    (including the cloud metadata endpoint ``169.254.169.254``), reserved,
    documentation, and unspecified addresses — as well as multicast.
    """
    try:
        addr = ipaddress.ip_address(ip)
    except ValueError:
        # If we cannot parse the literal, treat it as blocked (fail closed).
        return True
    return (not addr.is_global) or addr.is_multicast


def _redact_url_userinfo(url: str) -> str:
    """Return *url* with any ``user:pass@`` userinfo stripped for safe logging."""
    try:
        parsed = urlparse(url)
    except ValueError:
        return url
    if parsed.username is None and parsed.password is None and "@" not in parsed.netloc:
        return url
    host = parsed.hostname or ""
    if ":" in host:
        host = f"[{host}]"
    try:
        port = parsed.port
    except ValueError:
        netloc = parsed.netloc.rsplit("@", 1)[-1]
        return urlunparse(parsed._replace(netloc=netloc))
    netloc = f"{host}:{port}" if port is not None else host
    return urlunparse(parsed._replace(netloc=netloc))


def _has_unsafe_chars(value: str) -> bool:
    """Return True if *value* contains whitespace or ASCII/C1 control chars."""
    return any(
        ch.isspace() or ord(ch) < 0x20 or 0x7F <= ord(ch) <= 0x9F for ch in value
    )


def assert_safe_url_text(url: str) -> None:
    """Raise :class:`UrlGuardError` if *url* contains whitespace or control chars.

    ``urlparse`` silently strips tab/CR/LF, so a URL with embedded newlines
    still parses to a valid host while the raw string can inject extra lines
    into line-based formats (e.g. aria2c input files).
    """
    if _has_unsafe_chars(url):
        raise UrlGuardError(
            f"Refusing URL containing whitespace or control characters: {url!r}"
        )


def _resolve_host_ips(hostname: str, safe_url: str) -> tuple[str, ...]:
    """Resolve *hostname* to IP strings with a bounded short-TTL cache.

    Keying by ``(id(socket.getaddrinfo), hostname.lower())`` (plus a weak
    reference guard against address reuse) keeps monkeypatched tests isolated.
    Failed or empty resolutions are never cached.
    """
    resolver = socket.getaddrinfo
    key: _DnsCacheKey = (id(resolver), hostname.lower())
    now = time.monotonic()

    with _DNS_CACHE_LOCK:
        entry = _DNS_CACHE.get(key)
        if entry is not None:
            expires_at, cached_ips, resolver_ref = entry
            same_resolver = (
                resolver is _REAL_GETADDRINFO
                if resolver_ref is None
                else resolver_ref() is resolver
            )
            if same_resolver and now < expires_at:
                _DNS_CACHE.move_to_end(key)
                return cached_ips
            _DNS_CACHE.pop(key, None)

    try:
        infos = resolver(hostname, None)
    except OSError as exc:
        # Fail closed: a hostname we cannot resolve is treated as unsafe.
        raise UrlGuardError(
            f"Could not resolve hostname {hostname!r} for URL {safe_url}: {exc}"
        ) from exc

    ips: list[str] = []
    for family, _stype, _proto, _canon, sockaddr in infos:
        if family == socket.AF_INET:
            ips.append(str(sockaddr[0]))
        elif family == socket.AF_INET6:
            ips.append(str(sockaddr[0]).split("%", 1)[0])

    if not ips:
        raise UrlGuardError(
            f"Hostname {hostname!r} resolved to no addresses for URL {safe_url}"
        )

    resolved = tuple(ips)
    can_cache = True
    resolver_ref: weakref.ref[object] | None
    if resolver is _REAL_GETADDRINFO:
        resolver_ref = None
    else:
        try:
            resolver_ref = weakref.ref(resolver)
        except TypeError:
            resolver_ref = None
            can_cache = False

    if can_cache:
        expires_at = time.monotonic() + _DNS_CACHE_TTL_SECONDS
        with _DNS_CACHE_LOCK:
            _DNS_CACHE[key] = (expires_at, resolved, resolver_ref)
            _DNS_CACHE.move_to_end(key)
            while len(_DNS_CACHE) > _DNS_CACHE_MAX_ENTRIES:
                _DNS_CACHE.popitem(last=False)

    return resolved


def assert_public_url(url: str, *, allow: set[str] | None = None) -> None:
    """Raise :class:`UrlGuardError` if *url* points to a non-public network.

    Parameters
    ----------
    url:
        The URL to validate.
    allow:
        Optional set of hostnames (matched verbatim, case-insensitively) to
        always permit. Used for the documented private-BIGSdb workflow.

    The function performs the following checks in order:

    0. Reject URLs containing whitespace or control characters (always
       enforced, even when the private-URL bypass is enabled).
    1. If ``GMLST_ALLOW_PRIVATE_URLS`` is set, log a warning and return early.
    2. Parse the URL; reject anything that is not ``http`` or ``https``.
    3. Require a hostname (reject URLs with no host).
    4. If the hostname is in *allow*, return early.
    5. Resolve the hostname via :func:`socket.getaddrinfo` and reject if
       every resolved IP is in a blocked range. Literal IP addresses are
       checked directly without DNS resolution. DNS failures fail closed.
    """
    assert_safe_url_text(url)

    parsed = urlparse(url)
    safe_url = _redact_url_userinfo(url)
    if parsed.scheme not in ("http", "https"):
        raise UrlGuardError(
            f"Refusing non-http(s) URL (scheme={parsed.scheme!r}): {safe_url}"
        )

    if _ALLOW_PRIVATE:
        logger.warning(
            "SSRF guard bypassed by GMLST_ALLOW_PRIVATE_URLS for URL: %s",
            safe_url,
        )
        return

    hostname = parsed.hostname
    if not hostname:
        raise UrlGuardError(f"Refusing URL without a hostname: {safe_url}")

    allow_lower = {h.lower() for h in allow} if allow else set()
    if hostname.lower() in allow_lower:
        return

    # Try to interpret the hostname as a literal IP first; this avoids
    # unnecessary DNS lookups and also handles bracketed IPv6 in URLs.
    try:
        literal_ip = ipaddress.ip_address(hostname)
    except ValueError:
        literal_ip = None

    if literal_ip is not None:
        if _is_blocked_ip(str(literal_ip)):
            raise UrlGuardError(
                f"Refusing URL pointing at non-public IP {literal_ip}: {safe_url}"
            )
        return

    # Resolve the hostname and check every returned address. We fail if
    # *every* address is blocked — this permits dual-stack hosts that
    # return a public IPv4 alongside a blocked IPv6 (e.g. Teredo).
    ips = _resolve_host_ips(hostname, safe_url)

    blocked = [ip for ip in ips if _is_blocked_ip(ip)]
    if len(blocked) == len(ips):
        raise UrlGuardError(
            f"Refusing URL {hostname!r} resolves only to non-public IPs "
            f"({', '.join(blocked)}): {safe_url}"
        )


__all__ = ["UrlGuardError", "assert_public_url", "clear_dns_cache"]
