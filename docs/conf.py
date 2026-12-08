# Configuration file for the Sphinx documentation builder.
#
# For the full list of built-in configuration values, see the documentation:
# https://www.sphinx-doc.org/en/master/usage/configuration.html

import os
import re
import sys
sys.path.insert(0, os.path.abspath('../src/pryngles'))

# -- Project information -----------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#project-information

project = 'Pryngles'
copyright = '2026, Jorge I. Zuluaga, Sebastian Numpaque, Allard Veenstra, Jaime A. Alvarado-Montes, Mario Sucerquia'
author = 'Zuluaga et al.'
# The version is defined in one place, src/pryngles/version.py.  Read it as text,
# so that building the docs does not depend on importing the package.
_version_py = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'src', 'pryngles', 'version.py')
with open(_version_py) as f:
    release = re.search(r'^version\s*=\s*["\']([^"\']+)["\']', f.read(), re.M).group(1)

# -- General configuration ---------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#general-configuration

extensions = ['sphinx_mdinclude', 'sphinx.ext.autodoc', 'sphinx.ext.napoleon', 'sphinx.ext.viewcode']

napoleon_numpy_docstring = True
napoleon_google_docstring = False

templates_path = ['_templates']
exclude_patterns = ['_build', 'Thumbs.db', '.DS_Store',
                    # only ever mdinclude'd from include/tutorials/*.rst, never standalone pages
                    'include/tutorials/notebooks/*.md']
pygment_style = 'sphinx'


# -- Options for HTML output -------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#options-for-html-output

html_theme = "pydata_sphinx_theme"
html_theme_options = {
    "logo": {
        "image_light": "pryngles_logo.png",
        "image_dark": "pryngles_logo.png",
        "text": f"{project} {release} Documentation",
    },
    "external_links": [
    {"name": "Source", "url": "https://github.com/seap-udea/pryngles"},
  ]
    }