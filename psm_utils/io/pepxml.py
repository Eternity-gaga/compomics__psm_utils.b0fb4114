"""Interface with TPP pepXML PSM files."""

from __future__ import annotations

import logging
from collections import defaultdict
from pathlib import Path
from typing import List, Optional, Union

from pyteomics import pepxml, proforma

from psm_utils.io._base_classes import ReaderBase
from psm_utils.peptidoform import Peptidoform
from psm_utils.psm import PSM
from psm_utils.utils import mass_to_mz

logger = logging.getLogger(__name__)

STANDARD_SEARCHENGINE_SCORES = [
    "expect",
    "EValue",
    "Evalue",
    "SpecEValue",
    "xcorr",  # Fallback if no e-value is present
    "delta_dot",  # SpectraST
    "mzFidelity",
]


class PepXMLReader(ReaderBase):

    def __init__(self, filename: Union[str, Path], *args, score_key: str=
        None, **kwargs) ->None:
        """
        Reader for pepXML PSM files.

        Parameters
        ----------
        filename: str, pathlib.Path
            Path to PSM file.
        score_key: str, optional
            Name of the score metric to use as PSM score. If not provided, the score metric is
            inferred from a list of known search engine scores.

        """
        super().__init__(filename, *args, **kwargs)
        self.filename = str(filename)
        self.score_key = score_key
        self._pepxml = pepxml.read(self.filename)
        self._score_key = self.score_key if self.score_key else self._infer_score_name()

    def __iter__(self):
        """Iterate over file and return PSMs one-by-one."""
        for spectrum_query in self._pepxml:
            for search_hit in spectrum_query["search_hit"]:
                yield self._parse_psm(spectrum_query, search_hit)

    def _infer_score_name(self) ->str:
        """Infer the score from the list of known PSM scores."""
        first_psm = next(iter(self._pepxml))["search_hit"][0]
        for score_name in STANDARD_SEARCHENGINE_SCORES:
            if score_name in first_psm["search_score"]:
                return score_name
        raise ValueError(
            "Could not infer score name from available scores: "
            f"{list(first_psm['search_score'].keys())}"
        )

    @staticmethod
    def _parse_peptidoform(peptide: str, modifications: List[dict], charge:
        Optional[int]=None):
        """Parse pepXML peptide to :py:class:`~psm_utils.peptidoform.Peptidoform`."""
        proforma_string = peptide
        if modifications:
            for mod in modifications:
                position = mod["position"]
                mass = mod["mass"]
                if position == 0:  # N-term mod
                    proforma_string = f"[{mass}]-{proforma_string}"
                elif position == len(peptide) + 1:  # C-term mod
                    proforma_string = f"{proforma_string}-[{mass}]"
                else:  # Internal mod
                    proforma_string = (
                        proforma_string[:position] +
                        f"[{mass}]" +
                        proforma_string[position:]
                    )
        if charge is not None:
            proforma_string += f"/{charge}"
        return Peptidoform(proforma_string)

    def _parse_psm(self, spectrum_query: dict, search_hit: dict) ->PSM:
        """Parse pepXML PSM to :py:class:`~psm_utils.psm.PSM`."""
        peptidoform = self._parse_peptidoform(
            search_hit["peptide"],
            search_hit.get("modifications", []),
            spectrum_query.get("assumed_charge"),
        )
        return PSM(
            peptidoform=peptidoform,
            spectrum_id=spectrum_query["spectrum"],
            run=spectrum_query.get("spectrumNativeID", ""),
            is_decoy=search_hit.get("protein", "").startswith("DECOY_"),
            score=search_hit["search_score"][self._score_key],
            precursor_mz=mass_to_mz(
                spectrum_query["precursor_neutral_mass"],
                spectrum_query["assumed_charge"],
            ),
            retention_time=spectrum_query.get("retention_time_sec"),
            protein_list=[search_hit.get("protein", "")],
            source="pepXML",
            metadata={
                "search_engine": spectrum_query.get("search_engine"),
                "search_hit_rank": search_hit.get("hit_rank"),
            },
        )
