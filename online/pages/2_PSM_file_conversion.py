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
        """Create main page for PSM file conversion."""
        st.title("PSM File Conversion")
        
        # File upload section
        st.header("Input file")
        uploaded_file = st.file_uploader(
            "Upload PSM file", type=[ext.lstrip(".") for ext in FILETYPES]
        )
        
        # File type selection
        st.header("File type settings")
        col1, col2 = st.columns(2)
        with col1:
            input_type = st.selectbox(
                "Input file type (auto-detected if not specified)",
                ["Auto-detect"] + list(FILETYPES),
            )
        with col2:
            output_type = st.selectbox("Output file type", FILETYPES)
        
        # Convert button
        if st.button("Convert"):
            if uploaded_file is not None:
                self._convert(uploaded_file, input_type, output_type)
            else:
                st.error("Please upload a file first")

    def _convert(self, uploaded_file, input_type, output_type):
        """Convert PSM file between formats.
        
        Parameters
        ----------
        uploaded_file : UploadedFile
            File uploaded via Streamlit file_uploader
        input_type : str
            Input file type ("Auto-detect" or specific format)
        output_type : str
            Output file format
        """
        with NamedTemporaryFile(delete=False) as temp_file:
            temp_path = Path(temp_file.name)
            temp_path.write_bytes(uploaded_file.getvalue())
            
            if input_type == "Auto-detect":
                input_type = _infer_filetype(temp_path)
            
            try:
                output_path = temp_path.with_suffix(f".{output_type.lstrip('.')}")
                convert(temp_path, output_path, input_type, output_type)
                
                with open(output_path, "rb") as f:
                    st.download_button(
                        label="Download converted file",
                        data=f,
                        file_name=f"{Path(uploaded_file.name).stem}.{output_type.lstrip('.')}",
                    )
                
            except Exception as e:
                st.error(f"Conversion failed: {str(e)}")
            finally:
                if temp_path.exists():
                    temp_path.unlink()
                if output_path.exists():
                    output_path.unlink()


if __name__ == "__main__":
    StreamlitPageConvert()
