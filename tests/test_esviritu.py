"""
Tests for EsViritu installation configuration, environment mapping, and installer.
"""

import hashlib
import os
import sys
import types

import pytest

try:
    import decouple
except ImportError:
    decouple = types.ModuleType("decouple")

    def _config(key, default=None):
        if key in os.environ:
            return os.environ[key]
        if default is not None:
            return default
        raise KeyError(key)

    decouple.config = _config
    sys.modules["decouple"] = decouple

from install_scripts.modules import db_install
from install_scripts.modules.db_install import setup_install


def test_sources_yaml_esviritu_configuration():
    from load_sources import get_db_entry, get_software_install, list_software

    assert get_software_install("esviritu") is True

    tool = list_software()["conda_tools"]["esviritu"]
    assert tool["binary"] == "EsViritu"
    assert tool["yaml"] == "esviritu.yml"

    entry = get_db_entry("esviritu", "default")
    assert entry["url"] == (
        "https://zenodo.org/records/17716199/files/esviritu_db_v3.2.4.tar.gz"
    )
    assert entry["file"] == "esviritu_db_v3.2.4.tar.gz"
    assert entry["version"] == "3.2.4"
    assert entry["extract_dir"] == "v3.2.4"
    assert entry["md5"] == "24d85c1ec3cbffff12e921d2f39c91b2"
    assert entry["install"] is True


def test_esviritu_environment_mappings():
    from install_source import ENVS_PARAMS, INSTALL_PARAMS

    assert ENVS_PARAMS["ENVS"]["esviritu/esviritu_env"] == "esviritu.yml"
    assert INSTALL_PARAMS["ENVSDIR"]["esviritu"] == "esviritu/esviritu_env"


def test_televir_layout_esviritu_switch():
    from install_config import TelevirLayout

    layout = TelevirLayout()
    assert layout.install_esviritu is True
    assert TelevirLayout.SOFTWARE_NAMES["install_esviritu"] == (
        "esviritu",
        "default",
    )


@pytest.fixture
def esviritu_manager(tmp_path):
    home = tmp_path / "televir"
    (home / "metadata").mkdir(parents=True)
    params = {
        "HOME": str(home) + "/",
        "ENVSDIR": {
            "SOURCE": "",
            "ROOT": str(home / "environments") + "/",
            "esviritu": "esviritu/esviritu_env",
        },
        "REQUEST_REFERENCES": {"FILES": []},
    }
    manager = setup_install(params)
    manager.install_prep()
    return manager


def create_esviritu_files(db_root, extract_name="v3.2.4"):
    extract_dir = os.path.join(str(db_root), extract_name)
    os.makedirs(extract_dir, exist_ok=True)
    with open(os.path.join(extract_dir, "virus_pathogen_database.fna"), "w") as handle:
        handle.write(">v1\nACGT\n")
    with open(
        os.path.join(extract_dir, "virus_pathogen_database.all_metadata.tsv"), "w"
    ) as handle:
        handle.write("accession\nv1\n")
    return extract_dir


def test_install_esviritu_reuses_existing_database(esviritu_manager, monkeypatch):
    db_root = os.path.join(esviritu_manager.dbdir, "esviritu")
    extract_dir = create_esviritu_files(db_root)
    env_calls = []

    monkeypatch.setattr(
        esviritu_manager,
        "_set_esviritu_db_env",
        lambda path: env_calls.append(path) or True,
    )
    monkeypatch.setattr(
        db_install.subprocess,
        "run",
        lambda *args, **kwargs: (_ for _ in ()).throw(
            AssertionError("unexpected subprocess call")
        ),
    )

    assert esviritu_manager.install_esviritu() is True
    assert esviritu_manager.dbs["esviritu"]["default"]["db"] == extract_dir
    assert esviritu_manager.dbs["esviritu"]["default"]["version"] == "3.2.4"
    assert env_calls == [extract_dir]


def test_install_esviritu_test_mode_skips_download(esviritu_manager, monkeypatch):
    esviritu_manager.test = True
    monkeypatch.setattr(
        db_install.subprocess,
        "run",
        lambda *args, **kwargs: (_ for _ in ()).throw(
            AssertionError("unexpected subprocess call")
        ),
    )

    assert esviritu_manager.install_esviritu() is False
    assert esviritu_manager.dbs["esviritu"]["default"]["status"] == "test"


def test_install_esviritu_rejects_bad_md5(esviritu_manager, monkeypatch):
    payload = b"corrupt archive"

    def fake_run(cmd, check=False):
        if cmd[0] == "wget":
            with open(cmd[cmd.index("-O") + 1], "wb") as handle:
                handle.write(payload)
            return None
        raise AssertionError(f"unexpected command: {cmd}")

    monkeypatch.setattr(db_install, "get_db_entry", lambda category, name: {
        "url": "https://example.org/esviritu.tar.gz",
        "file": "esviritu.tar.gz",
        "version": "3.2.4",
        "extract_dir": "v3.2.4",
        "md5": "0" * 32,
        "description": "test database",
    })
    monkeypatch.setattr(db_install.subprocess, "run", fake_run)

    assert esviritu_manager.install_esviritu() is False
    archive = os.path.join(esviritu_manager.dbdir, "esviritu", "esviritu.tar.gz")
    assert not os.path.exists(archive)


def test_install_esviritu_downloads_extracts_and_sets_env(esviritu_manager, monkeypatch):
    payload = b"valid archive bytes"
    expected_md5 = hashlib.md5(payload).hexdigest()
    calls = []

    def fake_run(cmd, check=False):
        calls.append(cmd)
        if cmd[0] == "wget":
            with open(cmd[cmd.index("-O") + 1], "wb") as handle:
                handle.write(payload)
        elif cmd[0] == "tar":
            odir = cmd[cmd.index("-C") + 1]
            create_esviritu_files(odir)
        return None

    monkeypatch.setattr(db_install, "get_db_entry", lambda category, name: {
        "url": "https://example.org/esviritu.tar.gz",
        "file": "esviritu.tar.gz",
        "version": "3.2.4",
        "extract_dir": "v3.2.4",
        "md5": expected_md5,
        "description": "test database",
    })
    monkeypatch.setattr(db_install.subprocess, "run", fake_run)

    assert esviritu_manager.install_esviritu() is True

    extract_dir = os.path.join(
        esviritu_manager.dbdir, "esviritu", "v3.2.4"
    )
    assert esviritu_manager.dbs["esviritu"]["default"]["db"] == extract_dir
    assert esviritu_manager.dbs["esviritu"]["default"]["version"] == "3.2.4"
    assert esviritu_manager.dbs["esviritu"]["default"]["status"] == "success"
    assert not os.path.exists(
        os.path.join(esviritu_manager.dbdir, "esviritu", "esviritu.tar.gz")
    )

    conda_calls = [cmd for cmd in calls if cmd[0] == "conda"]
    assert len(conda_calls) == 1
    assert conda_calls[0][:7] == [
        "conda",
        "env",
        "config",
        "vars",
        "set",
        "-p",
        os.path.join(
            esviritu_manager.envs["ROOT"], "esviritu/esviritu_env"
        ),
    ]
    assert conda_calls[0][7] == f"ESVIRITU_DB={extract_dir}"


def test_install_esviritu_update_removes_existing_database(
    esviritu_manager, monkeypatch
):
    db_root = os.path.join(esviritu_manager.dbdir, "esviritu")
    os.makedirs(db_root, exist_ok=True)
    stale = os.path.join(db_root, "stale.txt")
    with open(stale, "w") as handle:
        handle.write("stale")
    esviritu_manager.update = True

    payload = b"updated archive bytes"
    expected_md5 = hashlib.md5(payload).hexdigest()

    def fake_run(cmd, check=False):
        if cmd[0] == "wget":
            with open(cmd[cmd.index("-O") + 1], "wb") as handle:
                handle.write(payload)
        elif cmd[0] == "tar":
            create_esviritu_files(cmd[cmd.index("-C") + 1])
        return None

    monkeypatch.setattr(db_install, "get_db_entry", lambda category, name: {
        "url": "https://example.org/esviritu.tar.gz",
        "file": "esviritu.tar.gz",
        "version": "3.2.4",
        "extract_dir": "v3.2.4",
        "md5": expected_md5,
        "description": "test database",
    })
    monkeypatch.setattr(db_install.subprocess, "run", fake_run)

    assert esviritu_manager.install_esviritu() is True
    assert not os.path.exists(stale)
