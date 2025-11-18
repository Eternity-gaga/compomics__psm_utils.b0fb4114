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
        """Display introductory content on the main page."""
        st.markdown(
            """
            # Welcome to psm_utils online

            psm_utils is a Python package for working with peptide-spectrum matches (PSMs)
            and proteomics search engine results. This web interface provides easy access
            to two main functionalities:

            1. **PSM Statistics**: Get detailed statistics and visualizations for your PSM files
            2. **File Conversion**: Convert between different PSM file formats

            Use the sidebar to navigate between different functionalities and configure
            your analysis.
            """
        )

    @abstractmethod
    def _main_page(self):
        raise NotImplementedError()

    def _sidebar(self):
        """Format sidebar."""
        st.sidebar.markdown(
            """
            # psm_utils online

            [![GitHub release](https://img.shields.io/github/v/release/compomics/psm_utils?include_prereleases&sort=semver&style=flat-square)](https://github.com/compomics/psm_utils/releases)
            [![GitHub](https://img.shields.io/github/license/compomics/psm_utils?style=flat-square)](https://github.com/compomics/psm_utils/blob/main/LICENSE)
            [![Twitter Follow](https://img.shields.io/twitter/follow/CompOmics?style=flat-square)](https://twitter.com/compomics)

            psm_utils is a Python package with utilities for parsing and handling
            peptide-spectrum matches (PSMs) and proteomics search engine results. It is
            mainly developed to be used in Python packages developed at CompOmics, such
            as [MS²PIP](https://github.com/compomics/ms2pip_c/),
            [DeepLC](https://github.com/compomics/deeplc/), and
            [MS²Rescore](https://github.com/compomics/ms2rescore/),
            but can be useful to anyone dealing with PSMs and PSM files.

            This web server is built on top of
            **[psm_utils](https://psm-utils.readthedocs.io/)** and allows you to easily
            get **PSM statistics** for any supported PSM file type, and to **convert
            search engine results** from one PSM file format into another.
            """
        )
