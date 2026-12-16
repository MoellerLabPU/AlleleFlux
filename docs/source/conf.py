import os
import sys

# Add project root to path for auto doc generation
sys.path.insert(0, os.path.abspath("../.."))

# Project information
project = "AlleleFlux"
copyright = "2024-2026, Siddhartha Uppal, Andrew Moeller"
author = "Siddhartha Uppal, Andrew Moeller"
version = "0.2.0"
release = "0.2.0"

# Extensions
extensions = [
    "sphinx.ext.autodoc",
    "sphinx.ext.viewcode",
    "sphinx.ext.napoleon",
    "sphinx.ext.intersphinx",
    "sphinx_autodoc_typehints",
    "myst_parser",
    "sphinx_copybutton",
    # Writes llms.txt (a short index of the pages) and llms-full.txt (every
    # page in one text file) into the built site, for use with AI assistants.
    "sphinx_llms_txt",
]

# sphinx-llms-txt: the one-paragraph description placed at the top of llms.txt.
# The pages it lists are the ones Sphinx builds, so exclude_patterns below
# (the bundled example datasets) applies to both files as well.
llms_txt_summary = (
    "AlleleFlux is a Snakemake workflow and a set of command-line tools for "
    "analysing allele-frequency changes in metagenome-assembled genomes "
    "across samples, groups and timepoints: quality control, statistical "
    "tests, parallelism and divergence scores, dN/dS, strain turnover and "
    "gene-level de novo accumulation."
)

# Source suffix configuration for both RST and MyST Markdown
source_suffix = {
    ".rst": "restructuredtext",
    ".md": "markdown",
}

# Templates
templates_path = ["_templates"]
# The bundled example datasets are data folders, not documentation pages: their
# generated README files and pipeline outputs are not built into the site.
exclude_patterns = ["examples/example_data_*"]

# HTML output options
# The address the built site is served from.  Read the Docs passes it to the
# build as READTHEDOCS_CANONICAL_URL (for example ".../en/latest/"); a local
# build has no such address and uses "/".  The page links in llms.txt are
# built on it, so without it they would point at the site root and miss the
# "/en/latest/" part.
html_baseurl = os.environ.get("READTHEDOCS_CANONICAL_URL", "/")
html_theme = "furo"
html_static_path = ["_static"]
html_title = "AlleleFlux Documentation"
html_favicon = None  # You can add a favicon later if needed

# Furo theme options
html_theme_options = {
    "light_css_variables": {
        "color-brand-primary": "#2980B9",
        "color-brand-content": "#2980B9",
    },
    "dark_css_variables": {
        "color-brand-primary": "#56B4E9",
        "color-brand-content": "#56B4E9",
    },
    "sidebar_hide_name": False,
    "navigation_with_keys": True,
}

# Autodoc settings
autodoc_member_order = "bysource"
autodoc_typehints = "description"
autodoc_typehints_format = "short"

# Napoleon settings (for Google/NumPy style docstrings)
napoleon_google_docstring = True
napoleon_numpy_docstring = True
napoleon_include_init_with_doc = False
napoleon_include_private_with_doc = False
napoleon_include_special_with_doc = True
napoleon_use_admonition_for_examples = False
napoleon_use_admonition_for_notes = False
napoleon_use_admonition_for_references = False
napoleon_use_ivar = False
napoleon_use_param = True
napoleon_use_rtype = True
napoleon_use_keyword = True
napoleon_custom_sections = None

# Intersphinx mapping
intersphinx_mapping = {
    "python": ("https://docs.python.org/3", None),
    "numpy": ("https://numpy.org/doc/stable/", None),
    "pandas": ("https://pandas.pydata.org/docs/", None),
}

# MyST parser settings
myst_enable_extensions = [
    "colon_fence",
    "deflist",
]
myst_heading_anchors = 3
