"""Security regression tests for the visual web app, API, CLI, and sequence lookup."""

from __future__ import annotations

import json
import logging
from pathlib import Path
from typing import Any

import pytest
from click.testing import CliRunner

from gmlst.cli import main
from gmlst.visual import api_routes
from gmlst.visual import cli as visual_cli
from gmlst.visual.app import create_visual_app
from gmlst.visual.sequence_diff import (
    _locate_scheme_dir,
    list_available_schemes,
    resolve_scheme_sequences,
)

_SMALL_TSV = "FILE\tL1\ns1\t1\ns2\t2\n"
_SMALL_ST_TSV = "FILE\tST\tL1\ns1\t1\t1\ns2\t2\t2\n"
_SECRET_SEQ = "ATGCCCTTTGGGAAA"


def _make_scheme(
    cache_root: Path, provider: str = "pubmlst", name: str = "demo"
) -> Path:
    scheme_dir = cache_root / provider / name
    scheme_dir.mkdir(parents=True)
    (scheme_dir / ".meta.json").write_text(
        json.dumps({"scheme_type": "mlst", "loci": ["arcC"]})
    )
    (scheme_dir / "arcC.tfa").write_text(">arcC_1\nATGAAA\n>arcC_2\nATGAAG\n")
    return scheme_dir


class TestSequenceDiffPathSafety:
    @pytest.mark.parametrize(
        "bad_locus",
        [
            "",
            "\x00",
            "arcC\x00x",
            "../secret",
            "../../secret",
            "a/b",
            "a\\b",
            "/etc/passwd",
            "..",
            "a..b",
        ],
    )
    def test_resolve_scheme_sequences_rejects_traversal_loci(
        self,
        tmp_path: Path,
        bad_locus: str,
    ) -> None:
        _make_scheme(tmp_path)
        (tmp_path / "pubmlst" / "secret.tfa").write_text(f">secret_1\n{_SECRET_SEQ}\n")
        (tmp_path / "secret.tfa").write_text(f">secret_1\n{_SECRET_SEQ}\n")

        with pytest.raises(ValueError, match="Invalid locus"):
            resolve_scheme_sequences(
                {bad_locus: {"1"}},
                scheme_id="pubmlst/demo",
                cache_root=tmp_path,
            )

    def test_resolve_scheme_sequences_rejects_traversal_without_scheme(
        self,
        tmp_path: Path,
    ) -> None:
        with pytest.raises(ValueError, match="Invalid locus"):
            resolve_scheme_sequences({"../secret": {"1"}}, cache_root=tmp_path)

    def test_resolve_scheme_sequences_rejects_symlink_escape(
        self,
        tmp_path: Path,
    ) -> None:
        scheme_dir = _make_scheme(tmp_path)
        outside = tmp_path / "outside.tfa"
        outside.write_text(f">escape_1\n{_SECRET_SEQ}\n")
        (scheme_dir / "escape.tfa").symlink_to(outside)

        with pytest.raises(ValueError, match="resolves outside scheme directory"):
            resolve_scheme_sequences(
                {"escape": {"1"}},
                scheme_id="pubmlst/demo",
                cache_root=tmp_path,
            )

    def test_api_pair_detail_blocks_traversal_locus_header(
        self,
        tmp_path: Path,
        monkeypatch: pytest.MonkeyPatch,
    ) -> None:
        _make_scheme(tmp_path)
        (tmp_path / "pubmlst" / "secret.tfa").write_text(
            f">secret_1\n{_SECRET_SEQ}\n>secret_2\n{_SECRET_SEQ}\n"
        )
        monkeypatch.setenv("GMLST_CACHE_DIR", str(tmp_path))

        app = create_visual_app(title="sec test")
        resp = app.test_client().post(
            "/api/pair-detail",
            json={
                "tsv": (
                    "FILE\tSCHEME\tarcC\t../secret\ns1\tdemo\t1\t1\ns2\tdemo\t2\t2\n"
                ),
                "left_label": "s1",
                "right_label": "s2",
            },
        )
        assert resp.status_code == 400
        assert _SECRET_SEQ not in resp.get_data(as_text=True)

    @pytest.mark.parametrize("with_valid_sibling", [False, True])
    def test_locate_scheme_dir_rejects_underscore_provider(
        self,
        tmp_path: Path,
        with_valid_sibling: bool,
    ) -> None:
        if with_valid_sibling:
            _make_scheme(tmp_path, "pubmlst", "demo")
        _make_scheme(tmp_path, "_internal", "hidden")

        listed_ids = [
            item["id"] for item in list_available_schemes(cache_root=tmp_path)
        ]
        assert "_internal/hidden" not in listed_ids

        with pytest.raises(ValueError, match="Invalid provider"):
            _locate_scheme_dir(
                scheme_id="_internal/hidden",
                tsv_scheme_hint="",
                target_loci={"arcC"},
                cache_root=tmp_path,
            )

    def test_api_pair_detail_rejects_underscore_provider(
        self,
        tmp_path: Path,
        monkeypatch: pytest.MonkeyPatch,
    ) -> None:
        _make_scheme(tmp_path, "pubmlst", "demo")
        _make_scheme(tmp_path, "_catalog", "secret")
        monkeypatch.setenv("GMLST_CACHE_DIR", str(tmp_path))

        app = create_visual_app(title="sec test")
        resp = app.test_client().post(
            "/api/pair-detail",
            json={
                "tsv": "FILE\tarcC\ns1\t1\ns2\t2\n",
                "left_label": "s1",
                "right_label": "s2",
                "scheme": "_catalog/secret",
            },
        )
        assert resp.status_code == 400
        assert "Invalid provider" in resp.get_json()["error"]


class TestHostAllowlistAndSameOrigin:
    @pytest.mark.parametrize(
        "attacker_host",
        [
            "evil.com",
            "evil.com:8787",
            "localhost.evil.com",
            "127.0.0.1.evil.com",
            "evil.com@localhost:8787",
            "localhost:8787/evil",
            "[::1",
            "localhost:abc",
        ],
    )
    def test_enforce_host_allowlist_blocks_get_and_post(
        self,
        attacker_host: str,
    ) -> None:
        app = create_visual_app(title="sec", enforce_host_allowlist=True)
        client = app.test_client()

        for path in ("/", "/health", "/api/schemes"):
            resp = client.get(path, headers={"Host": attacker_host})
            assert resp.status_code == 403, f"{path} allowed Host={attacker_host!r}"
            assert resp.content_type == "application/json"
            assert "error" in resp.get_json()

        # DNS rebinding: attacker sets Origin matching their own Host header.
        post_resp = client.post(
            "/api/mst",
            json={"tsv": ""},
            headers={"Host": attacker_host, "Origin": f"http://{attacker_host}"},
        )
        assert post_resp.status_code == 403
        assert post_resp.content_type == "application/json"
        assert "error" in post_resp.get_json()

    @pytest.mark.parametrize(
        "loopback_host",
        [
            "127.0.0.1:8787",
            "127.0.0.1",
            "localhost:8787",
            "LOCALHOST:8787",
            "localhost",
            "[::1]:8787",
            "[::1]",
        ],
    )
    def test_enforce_host_allowlist_allows_loopback_hosts(
        self,
        loopback_host: str,
    ) -> None:
        app = create_visual_app(title="sec", enforce_host_allowlist=True)
        client = app.test_client()

        get_resp = client.get("/health", base_url=f"http://{loopback_host}")
        assert get_resp.status_code == 200

        post_resp = client.post(
            "/api/mst",
            json={"tsv": ""},
            base_url=f"http://{loopback_host}",
            headers={"Origin": f"http://{loopback_host}"},
        )
        assert post_resp.status_code == 400

    def test_ipv6_loopback_does_not_log_non_loopback_warning(
        self,
        caplog: pytest.LogCaptureFixture,
    ) -> None:
        app = create_visual_app(title="sec", enforce_host_allowlist=False)
        client = app.test_client()

        with caplog.at_level(logging.WARNING, logger="gmlst_visual"):
            resp = client.post(
                "/api/mst",
                json={"tsv": ""},
                base_url="http://[::1]:8787",
            )
        assert resp.status_code == 400
        assert "non-loopback" not in caplog.text

        with caplog.at_level(logging.WARNING, logger="gmlst_visual"):
            resp2 = client.post(
                "/api/mst",
                json={"tsv": ""},
                base_url="http://internal.example:8787",
            )
        assert resp2.status_code == 400
        assert "non-loopback" in caplog.text

    @pytest.mark.parametrize(
        ("base_url", "headers", "expect_blocked"),
        [
            ("http://localhost:8787", {"Origin": "HTTP://LOCALHOST:8787"}, False),
            ("http://LOCALHOST:8787", {"Origin": "http://localhost:8787"}, False),
            ("http://[::1]:8787", {"Origin": "HTTP://[::1]:8787"}, False),
            (
                "http://localhost:8787",
                {"Referer": "HTTP://LOCALHOST:8787/index?x=1"},
                False,
            ),
            ("http://[::1]:8787", {"Referer": "HTTP://[::1]:8787/app"}, False),
            ("http://localhost:8787", {"Origin": "null"}, True),
            ("http://localhost:8787", {"Origin": "http://localhost:8787/extra"}, True),
            (
                "http://localhost:8787",
                {"Referer": "HTTPS://LOCALHOST:8787/app"},
                True,
            ),
            ("http://localhost:8787", {"Referer": "http://[::1/bad"}, True),
        ],
    )
    def test_origin_and_referer_case_normalization(
        self,
        base_url: str,
        headers: dict[str, str],
        expect_blocked: bool,
    ) -> None:
        app = create_visual_app(title="sec", enforce_host_allowlist=True)
        resp = app.test_client().post(
            "/api/mst",
            json={"tsv": ""},
            base_url=base_url,
            headers=headers,
        )
        if expect_blocked:
            assert resp.status_code == 403
            assert resp.get_json() == {"error": "Cross-origin requests are not allowed"}
        else:
            assert resp.status_code == 400


class TestVisualWebCliStartup:
    @pytest.mark.parametrize(
        ("host", "expect_allowlist", "expect_url_host", "expect_warning"),
        [
            ("127.0.0.1", True, "127.0.0.1", False),
            ("localhost", True, "localhost", False),
            ("LOCALHOST", True, "LOCALHOST", False),
            ("::1", True, "[::1]", False),
            ("[::1]", True, "[::1]", False),
            ("0.0.0.0", False, "0.0.0.0", True),
            ("::", False, "[::]", True),
        ],
    )
    def test_cmd_visual_web_allowlist_and_ipv6_url(
        self,
        monkeypatch: pytest.MonkeyPatch,
        host: str,
        expect_allowlist: bool,
        expect_url_host: str,
        expect_warning: bool,
    ) -> None:
        created_kwargs: list[dict[str, Any]] = []
        run_kwargs: list[dict[str, Any]] = []
        opened_urls: list[str] = []

        class _FakeApp:
            def run(self, **kwargs: Any) -> None:
                run_kwargs.append(kwargs)

        def _fake_create_app(**kwargs: Any) -> _FakeApp:
            created_kwargs.append(kwargs)
            return _FakeApp()

        class _ImmediateTimer:
            def __init__(self, interval: float, fn: Any) -> None:
                self.interval = interval
                self.fn = fn
                self.daemon = False
                self.cancelled = False

            def start(self) -> None:
                self.fn()

            def cancel(self) -> None:
                self.cancelled = True

        monkeypatch.setattr(visual_cli, "create_visual_app", _fake_create_app)
        monkeypatch.setattr(visual_cli.threading, "Timer", _ImmediateTimer)
        monkeypatch.setattr(visual_cli.webbrowser, "open", opened_urls.append)

        result = CliRunner().invoke(
            main,
            ["visual", "web", "--host", host, "--port", "8787", "--open-browser"],
        )

        assert result.exit_code == 0, result.output
        assert created_kwargs == [
            {
                "title": "gmlst visual web",
                "enforce_host_allowlist": expect_allowlist,
            }
        ]
        expected_url = f"http://{expect_url_host}:8787"
        assert f"Serving MST web app on {expected_url}" in result.output
        assert opened_urls == [expected_url]
        assert run_kwargs == [
            {"host": host, "port": 8787, "threaded": True, "use_reloader": False}
        ]
        assert ("WARNING: binding to" in result.output) is expect_warning


class TestApiTextFieldCaps:
    def test_max_text_field_bytes_defaults_to_64_mib(self) -> None:
        assert api_routes.MAX_TEXT_FIELD_BYTES == 64 * 1024 * 1024

    @pytest.mark.parametrize(
        ("endpoint", "payload", "expected_field"),
        [
            ("/api/mst", {"tsv": _SMALL_TSV, "metadata_tsv": "x" * 65}, "metadata_tsv"),
            ("/api/distance-matrix", {"tsv": "x" * 65}, "tsv"),
            (
                "/api/distance-matrix",
                {"tsv": _SMALL_TSV, "metadata_tsv": "x" * 65},
                "metadata_tsv",
            ),
            ("/api/allele-heatmap", {"tsv": "x" * 65}, "tsv"),
            (
                "/api/allele-heatmap",
                {"tsv": _SMALL_TSV, "metadata_tsv": "x" * 65},
                "metadata_tsv",
            ),
            (
                "/api/compare-results",
                {"left_tsv": "x" * 65, "right_tsv": _SMALL_ST_TSV},
                "left_tsv",
            ),
            (
                "/api/compare-results",
                {"left_tsv": _SMALL_ST_TSV, "right_tsv": "x" * 65},
                "right_tsv",
            ),
            (
                "/api/locus-diff",
                {"tsv": "x" * 65, "left_label": "s1", "right_label": "s2"},
                "tsv",
            ),
            (
                "/api/locus-diff",
                {
                    "tsv": _SMALL_TSV,
                    "metadata_tsv": "x" * 65,
                    "left_label": "s1",
                    "right_label": "s2",
                },
                "metadata_tsv",
            ),
            (
                "/api/pair-detail",
                {
                    "tsv": _SMALL_TSV,
                    "metadata_tsv": "x" * 65,
                    "left_label": "s1",
                    "right_label": "s2",
                },
                "metadata_tsv",
            ),
        ],
    )
    def test_oversized_text_fields_return_413_json(
        self,
        monkeypatch: pytest.MonkeyPatch,
        endpoint: str,
        payload: dict[str, str],
        expected_field: str,
    ) -> None:
        monkeypatch.setattr(api_routes, "MAX_TEXT_FIELD_BYTES", 64)
        app = create_visual_app(title="cap test")
        resp = app.test_client().post(endpoint, json=payload)

        assert resp.status_code == 413
        assert resp.content_type == "application/json"
        body = resp.get_json()
        assert expected_field in body["error"]

    def test_cap_checks_utf8_bytes_and_allows_exact_boundary(
        self,
        monkeypatch: pytest.MonkeyPatch,
    ) -> None:
        monkeypatch.setattr(api_routes, "MAX_TEXT_FIELD_BYTES", 64)
        client = create_visual_app(title="cap test").test_client()

        # 33 chars * 2 UTF-8 bytes = 66 bytes > 64 -> 413.
        over = client.post(
            "/api/mst",
            json={"tsv": _SMALL_TSV, "metadata_tsv": "é" * 33},
        )
        assert over.status_code == 413
        assert over.content_type == "application/json"

        # Exact 64-byte boundary -> allowed past the 413 check.
        meta_at_limit = "ID\tNote\ns1\t" + ("a" * (64 - len("ID\tNote\ns1\t")))
        assert len(meta_at_limit.encode("utf-8")) == 64
        ok = client.post(
            "/api/mst",
            json={"tsv": _SMALL_TSV, "metadata_tsv": meta_at_limit},
        )
        assert ok.status_code == 200

    def test_mst_and_pair_detail_main_tsv_keep_higher_cap(
        self,
        monkeypatch: pytest.MonkeyPatch,
        tmp_path: Path,
    ) -> None:
        monkeypatch.setattr(api_routes, "MAX_TEXT_FIELD_BYTES", 16)
        monkeypatch.setenv("GMLST_CACHE_DIR", str(tmp_path))
        tsv = (
            "FILE\tSCHEME\tST\tL1\tL2\n"
            "sample_one\tvpa\t1\t1\t1\n"
            "sample_two\tvpa\t2\t1\t2\n"
        )
        assert len(tsv) > 16
        client = create_visual_app(title="cap test").test_client()

        mst_resp = client.post("/api/mst", json={"tsv": tsv})
        assert mst_resp.status_code == 200

        pair_resp = client.post(
            "/api/pair-detail",
            json={"tsv": tsv, "left_label": "sample_one", "right_label": "sample_two"},
        )
        assert pair_resp.status_code == 200
