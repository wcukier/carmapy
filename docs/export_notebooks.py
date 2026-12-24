"""Convert Jupytext tutorial scripts into clean downloadable ``.ipynb`` files.

CARMApy keeps its tutorial notebooks in Jupytext percent format (``.py``) for
clean diffs in version control. This module converts those scripts into
standalone Jupyter notebooks (``.ipynb``) at documentation build time.

Hidden ReadTheDocs-only cells (marked with ``{"nbsphinx": "hidden"}``) are
stripped from the exported notebooks so users who download and run them locally
execute the real ``carma.run()`` calls rather than the documentation build shim.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import jupytext
import nbformat


DEFAULT_KERNELSPEC = {
    "display_name": "Python 3",
    "language": "python",
    "name": "python3",
}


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


def export_notebooks(notebooks_dir: Path, out_dir: Path) -> dict[str, Path]:
    """Export Jupytext ``.py`` notebooks to standalone ``.ipynb`` files.

    Returns a mapping from output filename (e.g. ``"1_my_first_carma.ipynb"``)
    to its written :class:`~pathlib.Path`.
    """
    notebooks_dir = Path(notebooks_dir)
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    exported: dict[str, Path] = {}
    expected_names: set[str] = set()

    for py_path in sorted(notebooks_dir.glob("*.py")):
        if not is_jupytext_notebook(py_path):
            continue
        nb = convert_notebook(py_path)
        ipynb_path = out_dir / f"{py_path.stem}.ipynb"
        expected_names.add(ipynb_path.name)

        content = nbformat.writes(nb)
        if not ipynb_path.exists() or ipynb_path.read_text(encoding="utf-8") != content:
            ipynb_path.write_text(content, encoding="utf-8")
        exported[ipynb_path.name] = ipynb_path

    # Remove stale generated files so deleted/renamed tutorials don't linger.
    for old in list(out_dir.glob("*.ipynb")) + list(out_dir.glob("*.zip")):
        if old.name not in expected_names:
            old.unlink()

    return exported


def main() -> None:
    docs_dir = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(
        description="Export CARMApy Jupytext tutorials to downloadable .ipynb files."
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
        help="Output directory for generated .ipynb files.",
    )
    args = parser.parse_args()
    written = export_notebooks(
        notebooks_dir=args.notebooks_dir,
        out_dir=args.out_dir,
    )
    for name, path in written.items():
        print(f"Wrote {name} -> {path}")


if __name__ == "__main__":
    main()
