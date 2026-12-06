import os
import sys
sys.path.insert(0, os.path.abspath('..'))

project = 'Computational Physics'
copyright = '2026, Mohamed Salem'
author = 'Mohamed Salem'
release = '1.0'

extensions = [
    'sphinx_rtd_theme',
    'sphinx.ext.mathjax',
    'sphinx.ext.autodoc',
    'sphinx_pyodide',
    'sphinx.ext.autosectionlabel',
    'myst_parser',  # <--- THIS IS THE MAGIC LINE THAT FIXES THE ERROR
]

autosectionlabel_prefix_document = True
autosectionlabel_maxdepth = 2

# Suppress the noisy warnings
suppress_warnings = ['autosectionlabel.*', 'ref.duplicate', 'toc.not_included']

html_theme = 'sphinx_rtd_theme'
html_baseurl = "https://salemph.github.io/computational_physics-course/"
html_title = "Computational Physics Documentation"

html_theme_options = {
    'navigation_depth': 4,
    'collapse_navigation': False,
    'sticky_navigation': True,
    'includehidden': True,
    'titles_only': False,
}

mathjax_path = "https://cdn.jsdelivr.net/npm/mathjax@3/es5/tex-mml-chtml.js"

source_suffix = {
    '.rst': 'restructuredtext',
    '.md': 'markdown',  # <--- THIS TELLS SPHINX TO READ MARKDOWN
}

# Suppress the last two Pandoc syntax highlighting glitches
suppress_warnings = ['misc.highlighting_failure']

