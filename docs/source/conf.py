# Configuration file for the Sphinx documentation builder.
#
# For the full list of built-in configuration values, see the documentation:
# https://www.sphinx-doc.org/en/master/usage/configuration.html

# -- Project information -----------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#project-information
import os
import sys

sys.path.insert(0, os.path.abspath('../..'))

project = 'pjvasp_package'
copyright = '2024-2026, J. Pei'
author = 'J. Pei'
release = '1.0.0'

# -- General configuration ---------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#general-configuration

extensions = [
    'sphinx.ext.autodoc',
    'sphinx.ext.napoleon',
    'sphinx.ext.mathjax',
    'sphinx.ext.todo',
    'sphinx.ext.viewcode',
    'sphinx.ext.intersphinx',
    'sphinx_copybutton',
]

# Cross-link to ASE, Python and NumPy documentation.
intersphinx_mapping = {
    'ase': ('https://docs.ase-lib.org/', None),
    'python': ('https://docs.python.org/3', None),
    'numpy': ('https://numpy.org/doc/stable/', None),
}

exclude_patterns = [
    'modules.rst',
    'mymetal.rst',
    'mymetal.calculate*.rst',
    'mymetal.io*.rst',
    'mymetal.ml.rst',
    'mymetal.post.rst',
    'mymetal.universial*.rst',
    'installation.rst',
    'quickstart.rst',
    'workflows.rst',
]

# Keep the documentation build independent of optional simulation runtimes.
autodoc_mock_imports = [
    'hetbuilder',
    'monty',
    'myvasp',
    'ovito',
    'palettable',
    'prettytable',
    'pymatgen',
    'torch',
    'torchvision',
]
autodoc_member_order = 'bysource'
autodoc_typehints = 'description'

# AIP (doi.org/10.1063/*) returns 403 to automated link checks even though
# the DOI links are valid, which made the weekly linkcheck job fail.
linkcheck_ignore = [
    r'https://doi\.org/10\.1063/.*',
]



# -- Options for HTML output -------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#options-for-html-output

html_theme = "sphinx_rtd_theme"
html_title = 'pjvasp_package Documentation'
html_theme_options = {
    'navigation_depth': 4,
    'collapse_navigation': False,
    'sticky_navigation': True,
}
html_static_path = ['_static']
html_css_files = ['css/custom.css']
