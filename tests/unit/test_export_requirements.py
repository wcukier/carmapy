"""Unit tests for docs/export_requirements.py."""

from __future__ import annotations

import importlib.util
import tomllib
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
DOCS_DIR = REPO_ROOT / "docs"
PYPROJECT_PATH = REPO_ROOT / "pyproject.toml"


def _load_exporter():
    spec = importlib.util.spec_from_file_location(
        "export_requirements", DOCS_DIR / "export_requirements.py"
    )
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


@pytest.mark.unit
def test_export_requirements_matches_pyproject(tmp_path):
    exporter = _load_exporter()
    out_path = tmp_path / "requirements.rst"
    written = exporter.export_requirements(PYPROJECT_PATH, out_path)
    assert written == out_path

    content = out_path.read_text(encoding="utf-8")
    meta = tomllib.loads(PYPROJECT_PATH.read_text(encoding="utf-8"))["project"]

    assert f"Python ``{meta['requires-python']}``" in content
    for dep in meta["dependencies"]:
        assert f"- ``{dep}``" in content
    for extra, deps in meta.get("optional-dependencies", {}).items():
        assert f'pip install "carmapy[{extra}]"' in content
        for dep in deps:
            assert f"- ``{dep}``" in content

    # Re-running with identical input is a no-op (preserves mtime).
    mtime_before = out_path.stat().st_mtime_ns
    exporter.export_requirements(PYPROJECT_PATH, out_path)
    assert out_path.stat().st_mtime_ns == mtime_before
