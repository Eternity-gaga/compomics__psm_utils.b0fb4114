"""psm_utils Streamlit-based web server."""

import os
from pathlib import Path
from tempfile import NamedTemporaryFile

import streamlit as st
from _base import StreamlitPage

from psm_utils.io import FILETYPES, READERS, WRITERS, _infer_filetype, convert


class StreamlitPageConvert(StreamlitPage):
    """Conversion page for psm_utils online Streamlit web server."""

    def _main_page(self):
        st.markdown(
            """
            ## PSM file conversion
            """
        )
        with st.form(key="main_form"):
            st.session_state["convert_input_file"] = st.file_uploader(
                label="Input PSM file",
            )
            st.session_state["convert_input_filetype"] = st.selectbox(
                label="Input PSM file type",
                options=["infer"] + list(READERS.keys()),
                index=0,
            )
            st.session_state["convert_output_filetype"] = st.selectbox(
                label="Output PSM file type",
                options=WRITERS.keys(),
                index=2,
            )

            submitted = st.form_submit_button("Convert")

        if submitted:
            if not self.state["convert_input_file"]:
                st.error("Input PSM file required.")
            else:
                self._convert()

    def _convert(self):
        """Convert PSM file between different file formats."""
        input_file = st.session_state["convert_input_file"]
        input_filetype = st.session_state["convert_input_filetype"]
        output_filetype = st.session_state["convert_output_filetype"]

        # Infer filetype if requested
        if input_filetype == "infer":
            input_filetype = _infer_filetype(input_file.name)
            if input_filetype is None:
                st.error("Could not infer input file type. Please select manually.")
                return

        # Create temporary input file
        with NamedTemporaryFile(delete=False, suffix=Path(input_file.name).suffix) as tmp_in:
            tmp_in.write(input_file.getvalue())
            tmp_in_path = tmp_in.name

        # Create temporary output file
        with NamedTemporaryFile(delete=False, suffix=FILETYPES[output_filetype]) as tmp_out:
            tmp_out_path = tmp_out.name

        try:
            # Perform conversion
            convert(tmp_in_path, tmp_out_path, input_filetype, output_filetype)

            # Provide download
            with open(tmp_out_path, "rb") as f:
                st.download_button(
                    label="Download converted file",
                    data=f,
                    file_name=Path(input_file.name).stem + FILETYPES[output_filetype],
                    mime="application/octet-stream",
                )
        finally:
            # Clean up temporary files
            if os.path.exists(tmp_in_path):
                os.unlink(tmp_in_path)
            if os.path.exists(tmp_out_path):
                os.unlink(tmp_out_path)


if __name__ == "__main__":
    StreamlitPageConvert()
