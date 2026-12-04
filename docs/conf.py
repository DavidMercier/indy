"""Sphinx configuration for the indy documentation."""

project = "indy"
html_title = "indy documentation"
html_theme = "alabaster"
html_logo = "assets/indy-icon.png"
html_favicon = "assets/indy-icon.ico"
html_theme_options = {
    "page_width": "min(1440px, calc(100% - 48px))",
    "sidebar_width": "300px",
}
html_static_path = ["_static"]
html_css_files = ["custom.css"]
exclude_patterns = ["_build"]
