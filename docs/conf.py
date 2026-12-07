"""Sphinx configuration of the Computational Physics course site.

The course pages (docs/<course>/...) and docs/_static/code are GENERATED from the
manuscripts in lecture/ by  scripts/build_docs.py  -- edit the manuscripts, not the
generated pages.  Build locally with

    python3 scripts/build_docs.py && sphinx-build -b html docs site/docs
"""
import os
import sys

sys.path.insert(0, os.path.abspath('_ext'))

project = 'Computational Physics'
author = 'Mohamed Salem'
copyright = '2026, Mohamed Salem'
release = '2.0'

extensions = [
    'myst_parser',
    'sphinx.ext.mathjax',
    'sphinx_copybutton',
    'runcode',
]

source_suffix = {'.md': 'markdown', '.rst': 'restructuredtext'}
root_doc = 'index'
exclude_patterns = ['_build', '_static/code/**', 'Thumbs.db', '.DS_Store']

myst_enable_extensions = ['dollarmath', 'amsmath', 'colon_fence', 'deflist']
myst_dmath_double_inline = True
myst_heading_anchors = 3
suppress_warnings = ['myst.header', 'misc.highlighting_failure']

html_theme = 'sphinx_book_theme'
html_title = 'Computational Physics'
html_baseurl = 'https://salemph.github.io/computational_physics-course/docs/'
html_static_path = ['_static']
html_css_files = ['course.css']
html_theme_options = {
    'repository_url': 'https://github.com/salemph/computational_physics-course',
    'repository_branch': 'main',
    'path_to_docs': 'docs',
    'use_repository_button': True,
    'use_download_button': True,
    'home_page_in_toc': True,
    'show_navbar_depth': 1,
    'show_toc_level': 2,
    'navigation_with_keys': True,
    'extra_footer': '<a href="https://salemph.github.io/computational_physics-course/">Course home</a> · Python cells run with '
                    '<a href="https://pyodide.org">Pyodide</a>, Fortran cells on '
                    '<a href="https://godbolt.org">Compiler Explorer</a>.',
}

# MathJax 3 with the AMS extensions (\tag, \operatorname, \boxed ...)
mathjax3_config = {'tex': {'tags': 'none'}}

# in-browser Python (Pyodide) and Fortran (Compiler Explorer) for the runnable cells
runcode_pyodide_url = 'https://cdn.jsdelivr.net/pyodide/v0.26.4/full/'
runcode_ce_url = 'https://godbolt.org'
