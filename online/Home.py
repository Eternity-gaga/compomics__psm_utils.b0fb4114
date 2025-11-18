"""psm_utils Streamlit-based web server."""

from _base import StreamlitPage


class StreamlitPageHome(StreamlitPage):
    def _main_page(self):
        raise NotImplementedError("This page is not implemented")


if __name__ == "__main__":
    StreamlitPageHome()
