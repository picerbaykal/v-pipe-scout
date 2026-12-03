import streamlit as st
import logging
from streamlit_theme import st_theme

import importlib

from utils.system_health import initialize_health_monitoring, display_global_system_status


def load_page(module: str, title: str):
    """The page function (subpages.<module>.app), or, when the page cannot be
    loaded, a small page that says why. One page that fails (a package the
    image does not have yet, a missing data file, an error in its code) must
    not take the whole app down: every page is imported here at start."""
    try:
        return importlib.import_module(f"subpages.{module}").app
    except Exception as exc:                      # noqa: BLE001 - any failure of one page
        logging.exception(f"page '{title}' (subpages.{module}) could not be loaded")
        missing = getattr(exc, "name", None) if isinstance(exc, ModuleNotFoundError) else None
        if missing and missing.split(".")[0] in ("subpages", "components", "process", "api", "utils"):
            missing = None                        # a file of the app itself, not a package
        reason = f"{type(exc).__name__}: {exc}"

        def broken():
            st.title(title)
            st.error(f"This page could not be loaded. {reason}")
            if missing:
                st.info(f"The package `{missing}` is missing in the running image. Rebuild the "
                        "app: `docker compose up -d --build`.")
            st.caption("The other pages are not affected.")

        broken.__name__ = f"broken_{module}"
        return broken


logging.basicConfig(level=logging.DEBUG, format='%(asctime)s - %(levelname)s - %(message)s')

if __name__ == "__main__":
    st.set_page_config(
        page_title="V-Pipe Scout",
        page_icon="https://cbg-ethz.github.io/V-pipe/favicon-32x32.png",
        layout="wide"
    )
    
    # Initialize health monitoring session state
    initialize_health_monitoring()
    
    # Create navigation with proper URLs for subpages, but hide the default navigation UI
    # to replace it with a custom navigation system in the sidebar for a more tailored user experience.
    # Page configurations
    PAGE_CONFIGS = [
        {"app": load_page("index", "Home"), "title": "Home", "icon": "🏠", "default": True, "url_path": None},
        {"app": load_page("signature_explorer", "Variant Signature Explorer"), "title": "Variant Signature Explorer", "icon": "🔍", "url_path": "signature-explorer"},
        {"app": load_page("abundance", "Variant Abundances"), "title": "Variant Abundances", "icon": "🧩", "url_path": "abundance"},
        {"app": load_page("abundance_cooc", "Abundance & Co-occurrence"), "title": "Abundance & Co-occurrence", "icon": "🧬", "url_path": "abundance-cooc"},
        {"app": load_page("coocurrences", "Co-occurrence"), "title": "Co-occurrence", "icon": "🔗", "url_path": "cooccurrence"},
        {"app": load_page("primer_probe_checker", "Primer & Probe Checker"), "title": "Primer & Probe Checker", "icon": "🔬",
         "url_path": "primer-probe-checker"},
    ]
    
    # Create pages dynamically from configurations
    pages = [
        st.Page(
            config["app"],
            title=config["title"],
            icon=config["icon"],
            default=config.get("default", False),
            url_path=config.get("url_path")
        )
        for config in PAGE_CONFIGS
    ]
    
    # Get the current page but hide the navigation UI
    current_page = st.navigation(pages, position="hidden")
    
    # Display the logo and create custom navigation in the sidebar
    with st.sidebar:
        # Get current theme and display appropriate logo
        theme = st_theme()
        
        # Display theme-appropriate logo
        if theme and theme.get('base') == 'dark':
            # Dark theme - use inverted logo
            st.image("images/logo/v-pipe-scout-inverted.png")
        else:
            # Light theme or unknown theme - use regular logo
            st.image("images/logo/v-pipe-scout.png")
        
        
        # Create custom navigation links using page_link
        for page in pages:
            st.page_link(page, label=page.title)
        
        # Display API status only when there are issues
        display_global_system_status()
    
    # Run the current page
    current_page.run()