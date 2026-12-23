"""Convert Jupytext tutorial scripts into clean downloadable ``.ipynb`` files.

CARMApy keeps its tutorial notebooks in Jupytext percent format (``.py``) for
clean diffs in version control. This module converts those scripts into
standalone Jupyter notebooks (``.ipynb``) and bundles the tutorials listed in
``docs/source/tutorials.rst`` into a single ``.zip`` archive for download.

Hidden ReadTheDocs-only cells (marked with ``{"nbsphinx": "hidden"}``) are
stripped from the exported notebooks so users who download and run them locally
execute the real ``carma.run()`` calls rather than the documentation build shim.
"""

from __future__ import annotations

import argparse
import re
import zipfile
from pathlib import Path

import jupytext
import nbformat


DEFAULT_KERNELSPEC = {
    "display_name": "Python 3",
    "language": "python",
    "name": "python3",
}

_ZIP_TIMESTAMP = (2026, 1, 1, 0, 0, 0)
_TUTORIAL_ENTRY_RE = re.compile(r"<?/?notebooks/([A-Za-z0-9_.-]+)\.py>?")


def is_jupytext_notebook(path: Path) -> bool:
    """Return True if *path* has a Jupytext YAML header."""
    in_header = False
    with path.open("r", encoding="utf-8") as fh:
        for idx, line in enumerate(fh):
            if idx > 40:
                break
            stripped = line.strip()
            if stripped == "# ---":
                if in_header:
                    break
                in_header = True
                continue
            if in_header and "jupytext:" in stripped:
                return True
    return False


def parse_tutorial_stems(tutorials_rst: Path) -> list[str]:
    """Extract ordered notebook stems referenced in ``tutorials.rst``."""
    text = tutorials_rst.read_text(encoding="utf-8")
    stems: list[str] = []
    for match in _TUTORIAL_ENTRY_RE.finditer(text):
        stem = match.group(1)
        if stem not in stems:
            stems.append(stem)
    return stems


def convert_notebook(py_path: Path) -> nbformat.NotebookNode:
    """Convert a Jupytext ``.py`` notebook to a clean standalone NotebookNode."""
    nb = jupytext.read(py_path, fmt="py:percent")

    # Strip ReadTheDocs-only hidden helper cells (e.g. Carma.run no-op shim and
    # .gz re-compression footer) so downloaded notebooks run normally locally.
    nb.cells = [
        cell
        for cell in nb.cells
        if cell.get("metadata", {}).get("nbsphinx") != "hidden"
    ]

    # Drop Jupytext pairing metadata and normalize the local kernelspec so
    # Jupyter opens the downloaded file cleanly in any Python 3 environment.
    nb.metadata.pop("jupytext", None)
    nb.metadata["kernelspec"] = dict(DEFAULT_KERNELSPEC)

    # Assign deterministic cell IDs so repeated builds produce identical files.
    for idx, cell in enumerate(nb.cells):
        cell["id"] = f"{py_path.stem}-{idx:03d}"

    return nb


def export_notebooks(
    notebooks_dir: Path,
    out_dir: Path,
    tutorials_rst: Path | None = None,
    zip_name: str = "carmapy_tutorials.zip",
) -> dict[str, Path]:
    """Export Jupytext ``.py`` notebooks to ``.ipynb`` and a combined ``.zip``.

    Returns a mapping from output filename (e.g. ``"1_my_first_carma.ipynb"``,
    ``"carmapy_tutorials.zip"``) to its written :class:`~pathlib.Path`.
    """
    notebooks_dir = Path(notebooks_dir)
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    # Remove stale generated files so deleted/renamed tutorials don't linger.
    for old in list(out_dir.glob("*.ipynb")) + list(out_dir.glob("*.zip")):
        old.unlink()

    exported: dict[str, Path] = {}
    stems_written: dict[str, Path] = {}

    for py_path in sorted(notebooks_dir.glob("*.py")):
        if not is_jupytext_notebook(py_path):
            continue
        nb = convert_notebook(py_path)
        ipynb_path = out_dir / f"{py_path.stem}.ipynb"
        with ipynb_path.open("w", encoding="utf-8") as fh:
            nbformat.write(nb, fh)
        stems_written[py_path.stem] = ipynb_path
        exported[ipynb_path.name] = ipynb_path

    # Bundle tutorials in the order they appear in tutorials.rst (or all
    # exported notebooks if tutorials_rst is not supplied).
    if tutorials_rst is not None and Path(tutorials_rst).exists():
        ordered_stems = [
            s for s in parse_tutorial_stems(Path(tutorials_rst)) if s in stems_written
        ]
    else:
        ordered_stems = list(stems_written.keys())

    if ordered_stems:
        zip_path = out_dir / zip_name
        folder_prefix = Path(zip_name).stem
        with zipfile.ZipFile(zip_path, "w", compression=zipfile.ZIP_DEFLATED) as zf:
            for stem in ordered_stems:
                ipynb_path = stems_written[stem]
                info = zipfile.ZipInfo(
                    filename=f"{folder_prefix}/{ipynb_path.name}",
                    date_time=_ZIP_TIMESTAMP,
                )
                info.compress_type = zipfile.ZIP_DEFLATED
                info.external_attr = 0o644 << 16
                zf.writestr(info, ipynb_path.read_bytes())
        exported[zip_path.name] = zip_path

    return exported


def main() -> None:
    docs_dir = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(
        description="Export CARMApy Jupytext tutorials to downloadable .ipynb and .zip files."
    )
    parser.add_argument(
        "--notebooks-dir",
        type=Path,
        default=docs_dir / "source" / "notebooks",
        help="Directory containing Jupytext .py notebooks.",
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=docs_dir / "source" / "_generated_notebooks",
        help="Output directory for generated .ipynb files and zip archive.",
    )
    parser.add_argument(
        "--tutorials-rst",
        type=Path,
        default=docs_dir / "source" / "tutorials.rst",
        help="Path to tutorials.rst defining which notebooks go in the zip bundle.",
    )
    parser.add_argument(
        "--zip-name",
        default="carmapy_tutorials.zip",
        help="Filename for the bundled tutorials zip archive.",
    )
    args = parser.parse_args()
    written = export_notebooks(
        notebooks_dir=args.notebooks_dir,
        out_dir=args.out_dir,
        tutorials_rst=args.tutorials_rst,
        zip_name=args.zip_name,
    )
    for name, path in written.items():
        print(f"Wrote {name} -> {path}")


if __name__ == "__main__":
    main()
