from __future__ import annotations

import importlib

import pytest


def test_provider_registry_uses_env_base_urls(monkeypatch) -> None:
    monkeypatch.setenv("GMLST_PUBMLST_BASE_URL", "http://127.0.0.1:8000/api/db")
    monkeypatch.setenv("GMLST_PASTEUR_BASE_URL", "http://127.0.0.1:9000/api/db")

    import gmlst.database.providers as providers

    providers = importlib.reload(providers)
    pubmlst = providers.get_provider("pubmlst")
    pasteur = providers.get_provider("pasteur")

    assert pubmlst._base_url == "http://127.0.0.1:8000/api/db"
    assert pasteur._base_url == "http://127.0.0.1:9000/api/db"

    monkeypatch.delenv("GMLST_PUBMLST_BASE_URL")
    monkeypatch.delenv("GMLST_PASTEUR_BASE_URL")
    importlib.reload(providers)


def test_provider_registry_registers_private_bigsdb_from_env(monkeypatch) -> None:
    monkeypatch.setenv("GMLST_PRIVATE_BIGSDB_URL", "http://127.0.0.1:7000/api/db")
    monkeypatch.setenv("GMLST_PRIVATE_BIGSDB_NAME", "labdb")
    monkeypatch.setenv("GMLST_PRIVATE_BIGSDB_LABEL", "Lab BIGSdb")

    import gmlst.database.providers as providers

    providers = importlib.reload(providers)
    assert "labdb" in providers.AVAILABLE_PROVIDERS
    labdb = providers.get_provider("labdb")
    assert labdb._base_url == "http://127.0.0.1:7000/api/db"
    assert labdb._label == "Lab BIGSdb"

    monkeypatch.delenv("GMLST_PRIVATE_BIGSDB_URL")
    monkeypatch.delenv("GMLST_PRIVATE_BIGSDB_NAME")
    monkeypatch.delenv("GMLST_PRIVATE_BIGSDB_LABEL")
    importlib.reload(providers)


def test_provider_registry_rejects_invalid_private_name(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    import gmlst.database.providers as providers

    for bad_name in ("../../pwned", "a/b", ".hidden", "a..b", "bad name"):
        monkeypatch.setenv("GMLST_PRIVATE_BIGSDB_URL", "http://127.0.0.1:7000/api/db")
        monkeypatch.setenv("GMLST_PRIVATE_BIGSDB_NAME", bad_name)
        try:
            with pytest.raises(ValueError, match="Invalid provider"):
                importlib.reload(providers)
        finally:
            monkeypatch.delenv("GMLST_PRIVATE_BIGSDB_URL", raising=False)
            monkeypatch.delenv("GMLST_PRIVATE_BIGSDB_NAME", raising=False)
            importlib.reload(providers)


def test_provider_registry_rejects_colliding_private_name(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    import gmlst.database.providers as providers

    for builtin in ("pubmlst", "PASTEUR", "enterobase", "cgmlst"):
        monkeypatch.setenv("GMLST_PRIVATE_BIGSDB_URL", "http://127.0.0.1:7000/api/db")
        monkeypatch.setenv("GMLST_PRIVATE_BIGSDB_NAME", builtin)
        try:
            with pytest.raises(ValueError, match="collides with a built-in provider"):
                importlib.reload(providers)
        finally:
            monkeypatch.delenv("GMLST_PRIVATE_BIGSDB_URL", raising=False)
            monkeypatch.delenv("GMLST_PRIVATE_BIGSDB_NAME", raising=False)
            importlib.reload(providers)


def test_provider_registry_empty_env_vars_fall_back_to_defaults(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    import gmlst.database.providers as providers

    monkeypatch.setenv("GMLST_PUBMLST_BASE_URL", "   ")
    monkeypatch.setenv("GMLST_PASTEUR_BASE_URL", "")
    monkeypatch.setenv("GMLST_PRIVATE_BIGSDB_URL", "http://127.0.0.1:7000/api/db")
    monkeypatch.setenv("GMLST_PRIVATE_BIGSDB_NAME", "  ")
    monkeypatch.setenv("GMLST_PRIVATE_BIGSDB_LABEL", "")
    try:
        providers = importlib.reload(providers)
        assert providers.get_provider("pubmlst")._base_url == (
            "https://rest.pubmlst.org/db"
        )
        assert providers.get_provider("pasteur")._base_url == (
            "https://bigsdb.pasteur.fr/api/db"
        )
        private = providers.get_provider("private")
        assert private._label == "Private BIGSdb"
    finally:
        for var in (
            "GMLST_PUBMLST_BASE_URL",
            "GMLST_PASTEUR_BASE_URL",
            "GMLST_PRIVATE_BIGSDB_URL",
            "GMLST_PRIVATE_BIGSDB_NAME",
            "GMLST_PRIVATE_BIGSDB_LABEL",
        ):
            monkeypatch.delenv(var, raising=False)
        importlib.reload(providers)
