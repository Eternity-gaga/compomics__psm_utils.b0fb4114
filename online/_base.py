"""Base classes for psm_utils online Streamlit web server."""

from abc import ABC, abstractmethod

import streamlit as st


class StreamlitPage(ABC):
    """Base class for psm_utils online Streamlit web server."""

    def __init__(self) -> None:
        self.state = st.session_state

        st.set_page_config(
            page_title="psm_utils online",
            page_icon=":rocket:",
            layout="centered",
            initial_sidebar_state="expanded",
        )

        # Instantiate session_state items
        stateful_items = [
            "input_file",
            "output_file",
            "input_filetype",
            "output_filetype",
            "fdr_threshold",
            "reverse",
            "log_scale",
            "file_state",
            "psm_list",
            "psm_df",
            "percolator_score_column",
            "convert_input_file",
            "convert_input_filetype",
            "convert_output_filetype",
        ]
        for item in stateful_items:
            if item not in self.state:
                self.state[item] = None

        self._preface()
        self._main_page()
        self._sidebar()

    def _preface(self):
        st.markdown(
            """
            # psm_utils online

            **psm_utils online** is a [Streamlit](http://streamlit.io/)-based web server,
            built on top of the [psm_utils](https://psm-utils.readthedocs.io/) Python
            package. It allows you to easily get **proteomics peptide-spectrum match
            (PSM) statistics** for any supported PSM file type, and to **convert search
            engine results** from one PSM file format into another.

            **👈 Select a page from the sidebar to get started!**<br>
            **📖 Learn more about psm_utils on
            [readthedocs.io](https://psm-utils.readthedocs.io/)**<br>
            **💻 Find the source code on
            [github.com](https://github.com/compomics/psm_utils)**<br>
            """,
            unsafe_allow_html=True,
        )

    @abstractmethod
    def _main_page(self):
        raise NotImplementedError()

    def _sidebar(self):
        """Format sidebar."""
        with st.sidebar:
            st.markdown(
                """
                ## Navigation
                - **Home**: Overview of psm_utils online
                - **Statistics**: Get PSM statistics
                - **Converter**: Convert between PSM file formats
            
                ## About
                [psm_utils](https://psm-utils.readthedocs.io/) is a Python package for 
                working with proteomics PSM files.
            
                ## Links
                - [Documentation](https://psm-utils.readthedocs.io/)
                - [GitHub](https://github.com/compomics/psm_utils)
                - [Report Issue](https://github.com/compomics/psm_utils/issues)
                """
            )
