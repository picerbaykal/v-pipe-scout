import streamlit as st
import logging
from streamlit_theme import st_theme

import subpages.index as index
import subpages.resistance as resistance
import subpages.proportion as proportion
import subpages.proportion as proportion
import subpages.signature_explorer as signature_explorer
import subpages.abundance as abundance
import subpages.untracked as untracked
import subpages.region as region
import subpages.coocurrences as coocurrences
import subpages.abundance_cooc as abundance_cooc
from subpages import primer_probe_checker
from utils.system_health import initialize_health_monitoring, display_global_system_status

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
        {"app": index.app, "title": "Home", "icon": "🏠", "default": True, "url_path": None},
        {"app": resistance.app, "title": "Resistance Mutations", "icon": "🧬", "url_path": "resistance"},
        {"app": proportion.app, "title": "Search by Proportion", "icon": "🧮", "url_path": "proportion"},
        {"app": untracked.app, "title": "Untracked Mutations", "icon": "👀", "url_path": "untracked"},
        {"app": signature_explorer.app, "title": "Variant Signature Explorer", "icon": "🔍", "url_path": "signature-explorer"},
        {"app": abundance.app, "title": "Variant Abundances", "icon": "🧩", "url_path": "abundance"},
        {"app": abundance_cooc.app, "title": "Abundance & Co-occurrence", "icon": "🧬", "url_path": "abundance-cooc"},
        {"app": region.app, "title": "Region Explorer", "icon": "📍", "url_path": "region"},
        {"app": coocurrences.app, "title": "Co-occurrence", "icon": "🔗", "url_path": "cooccurrence"},
        {"app": primer_probe_checker.app, "title": "Primer & Probe Checker", "icon": "🔬",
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