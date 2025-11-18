"""Base classes for psm_utils online Streamlit web server."""

from abc import ABC, abstractmethod

import streamlit as st


class StreamlitPage(ABC):
    """Base class for psm_utils online Streamlit web server."""

    def __init__(self) -> None:
        """Initialize the Streamlit page with basic configuration."""
        st.set_page_config(
            page_title="PSM Utils",
            page_icon=":microscope:",
            layout="wide",
        )

    def _preface(self):
        """Add title and basic introduction to the page."""
        st.title("PSM Utils Online")
        st.write(
            "Welcome to psm_utils online - a web interface for peptide-spectrum match analysis."
        )

    @abstractmethod
    def _main_page(self):
        """Main page content to be implemented by child classes."""
        pass

    def _sidebar(self):
        """Format sidebar with common elements."""
        with st.sidebar:
            st.header("About")
            st.write(
                "psm_utils is a Python package for working with peptide-spectrum matches."
            )
            st.markdown("---")
            st.markdown(
                "### [GitHub Repository](https://github.com/compomics/psm_utils)"
            )
