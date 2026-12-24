"""Unit tests for docs/export_notebooks.py."""

from __future__ import annotations

import importlib.util
from pathlib import Path

import pytest

pytest.importorskip("jupytext")
nbformat = pytest.importorskip("nbformat")

REPO_ROOT = Path(__file__).resolve().parents[2]
DOCS_DIR = REPO_ROOT / "docs"
NOTEBOOKS_DIR = DOCS_DIR / "source" / "notebooks"


def _load_exporter():
    spec = importlib.util.spec_from_file_location(
        "export_notebooks", DOCS_DIR / "export_notebooks.py"
    )
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


@pytest.mark.unit
def test_is_jupytext_notebook(tmp_path):
    exporter = _load_exporter()
    assert exporter.is_jupytext_notebook(NOTEBOOKS_DIR / "1_my_first_carma.py")

    plain = tmp_path / "helper.py"
    plain.write_text("import carmapy\nprint('hello')\n", encoding="utf-8")
    assert not exporter.is_jupytext_notebook(plain)


@pytest.mark.unit
def test_export_notebooks_strips_hidden_cells_and_is_idempotent(tmp_path):
    exporter = _load_exporter()
    out_dir = tmp_path / "out"
    exported = exporter.export_notebooks(
        notebooks_dir=NOTEBOOKS_DIR,
        out_dir=out_dir,
    )

    expected_tutorials = [
        "1_my_first_carma",
        "2_results",
        "3_generating_spectra_with_picaso",
        "4_custom_condensates",
        "5_2d_carmapy",
    ]
    for stem in expected_tutorials:
        ipynb_name = f"{stem}.ipynb"
        assert ipynb_name in exported
        nb = nbformat.read(exported[ipynb_name], as_version=4)
        nbformat.validate(nb)

        assert "jupytext" not in nb.metadata
        assert nb.metadata["kernelspec"]["name"] == "python3"
        assert len(nb.cells) > 0
        for cell in nb.cells:
            assert cell.get("metadata", {}).get("nbsphinx") != "hidden"
            assert "_rtd_run" not in cell.source
            assert "RUN_CARMA" not in cell.source

    assert not list(out_dir.glob("*.zip"))

    # Re-running with unchanged inputs leaves existing files untouched.
    first_path = exported["1_my_first_carma.ipynb"]
    mtime_before = first_path.stat().st_mtime_ns
    exporter.export_notebooks(notebooks_dir=NOTEBOOKS_DIR, out_dir=out_dir)
    assert first_path.stat().st_mtime_ns == mtime_before
