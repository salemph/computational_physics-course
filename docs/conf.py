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
]
autosectionlabel_prefix_document = True
autosectionlabel_maxdepth = 2
html_theme = 'sphinx_rtd_theme'
html_baseurl = "https://salemph.github.io/computational_physics-course/"
html_title = "Computational Physics Documentation"

# Options to make the theme look exactly like OpenMC
html_theme_options = {
    'navigation_depth': 4,
    'collapse_navigation': False,
    'sticky_navigation': True,
    'includehidden': True,
    'titles_only': False,
}

# Enable MathJax for LaTeX equations
mathjax_path = "https://cdn.jsdelivr.net/npm/mathjax@3/es5/tex-mml-chtml.js"

source_suffix = {
    '.rst': 'restructuredtext',
    '.md': 'markdown',
}

# Silence harmless duplicate label warnings
suppress_warnings = ['autosectionlabel.*', 'ref.duplicate']
