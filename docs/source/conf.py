# Configuration file for the Sphinx documentation builder.
#
# For the full list of built-in configuration values, see the documentation:
# https://www.sphinx-doc.org/en/master/usage/configuration.html

# -- Project information -----------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#project-information


import os
import sys
import glob
import gzip
import shutil
from importlib.metadata import version as _get_version
from pathlib import Path
sys.path.insert(0, os.path.abspath('../../src/'))
sys.path.insert(0, os.path.abspath('..'))

from export_notebooks import export_notebooks as _export_notebooks
from export_requirements import export_requirements as _export_requirements


def _decompress_notebook_data():
    """Decompress ``*.gz`` data files shipped alongside the notebooks.

    Large CARMA result files (e.g. ``my_first_carma.txt``,
    ``rates_my_first_carma.txt``) are committed in gzip-compressed form to keep
    them well under GitHub's file-size limits without needing git LFS. The
    notebooks read the raw ``.txt`` files, so decompress any ``*.gz`` whose
    decompressed counterpart is missing or stale before Sphinx executes them.
    """
    notebooks_dir = os.path.join(os.path.dirname(__file__), "notebooks")
    for gz_path in glob.glob(os.path.join(notebooks_dir, "**", "*.gz"),
                             recursive=True):
        out_path = gz_path[:-len(".gz")]
        if (os.path.exists(out_path)
                and os.path.getmtime(out_path) >= os.path.getmtime(gz_path)):
            continue
        with gzip.open(gz_path, "rb") as src, open(out_path, "wb") as dst:
            shutil.copyfileobj(src, dst)


_decompress_notebook_data()

os.environ.setdefault("CARMAPY_DOCS_BUILD", "1")

_docs_source_dir = Path(__file__).resolve().parent
_export_notebooks(
    notebooks_dir=_docs_source_dir / "notebooks",
    out_dir=_docs_source_dir / "_generated_notebooks",
)
_export_requirements(
    pyproject_path=_docs_source_dir.parent.parent / "pyproject.toml",
    out_path=_docs_source_dir / "requirements.rst",
)

if os.environ.get("READTHEDOCS") == "True":
    _repo_root = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
    _refdata = os.path.join(_repo_root, "picaso", "reference")
    os.environ.setdefault("picaso_refdata", _refdata)

    # The STScI synphot tarballs extract under a ``grp/redcat/trds/`` prefix, so
    # the stellar grids do not sit directly under ``stellar_grids/``. Locate the
    # phoenix catalog and point PYSYN_CDBS at the dir that contains ``grid/`` so
    # pysynphot can find ``grid/phoenix/catalog.fits``.
    _stellar_grids = os.path.join(_refdata, "stellar_grids")
    _catalogs = glob.glob(
        os.path.join(_stellar_grids, "**", "grid", "phoenix", "catalog.fits"),
        recursive=True,
    )
    if _catalogs:
        # .../grid/phoenix/catalog.fits -> .../  (parent of grid/)
        _pysyn_cdbs = os.path.dirname(
            os.path.dirname(os.path.dirname(_catalogs[0]))
        )
    else:
        _pysyn_cdbs = _stellar_grids
    os.environ.setdefault("PYSYN_CDBS", _pysyn_cdbs)

else:
    os.environ["PYSYN_CDBS"]     = "/Users/wcukier/Library/CloudStorage/Dropbox/Research/Projects/2026/2026-Brown Dwarfs/picaso/PYSYN_CDBS"
    os.environ["picaso_refdata"] = "/Users/wcukier/Library/CloudStorage/Dropbox/Research/Projects/2026/2026-Brown Dwarfs/picaso/reference"


project = 'carmapy'
copyright = '2025, Wolf Cukier'
author = 'Wolf Cukier'
release = _get_version('carmapy')

# -- General configuration ---------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#general-configuration

extensions = ['sphinx.ext.napoleon',
              'sphinx.ext.mathjax',
              'sphinx.ext.autodoc',
              'sphinx.ext.autosummary',
              'sphinx_autodoc_typehints',
              'nbsphinx']

templates_path = ['_templates']
exclude_patterns = [
    '_generated_notebooks',
    'conf.py',
    'notebooks/README.md',
    'notebooks/regen_2d.py',
]


# autodoc_default_options = {
#     'members': True,
#     'undoc-members': True,
#     'show-inheritance': True,
#     'inherited-members': True,
# }


nbsphinx_allow_errors = True
autodoc_typehints = "description"
autosummary_generate = True
nbsphinx_execute = 'auto'
nbsphinx_timeout = 1800

nbsphinx_custom_formats = {
    ".py": ["jupytext.reads", {"fmt": "py:percent"}],
}

# -- Options for HTML output -------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#options-for-html-output

html_theme = 'sphinx_book_theme'
html_static_path = ['_static']
html_logo = "logo.png"
html_theme_options = {
    'logo_only': True,
}

nbsphinx_prolog = """
{% if env.docname.startswith('notebooks/') %}
{% set nb_stem = env.docname.split('/')[-1] %}
.. note::
   Download this tutorial as a Jupyter notebook: :download:`{{ nb_stem }}.ipynb </_generated_notebooks/{{ nb_stem }}.ipynb>`
{% endif %}
"""

# Pages that remain in the sidebar toctree but are skipped when stepping
# through the documentation with the bottom previous/next arrows.
_SKIP_IN_ARROWS = {"requirements"}


def _skip_pages_in_prev_next(app, pagename, templatename, context, doctree):
    relations = getattr(app.builder, "relations", None)
    if not relations or pagename not in relations:
        return
    titles = app.env.titles
    for key, idx in (("prev", 1), ("next", 2)):
        target = relations[pagename][idx]
        if target not in _SKIP_IN_ARROWS:
            continue
        while target in _SKIP_IN_ARROWS:
            rel = relations.get(target)
            target = rel[idx] if rel else None
        if target and target in titles:
            context[key] = {
                "link": app.builder.get_relative_uri(pagename, target),
                "title": app.builder.render_partial(titles[target])["title"],
            }
        else:
            context[key] = None


def setup(app):
    app.connect("html-page-context", _skip_pages_in_prev_next)
