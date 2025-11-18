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
    def __init__(self, filename: Union[str, Path], *args, score_key: str = None, **kwargs) -> None:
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
        self.score_key = score_key or self._infer_score_name()

    def __iter__(self):
        """Iterate over file and return PSMs one-by-one."""
        with pepxml.read(str(self.filename)) as reader:
            for spectrum_query in reader:
                if "search_hit" not in spectrum_query:
                    continue
                for search_hit in spectrum_query["search_hit"]:
                    yield self._parse_psm(spectrum_query, search_hit)

    def _infer_score_name(self) -> str:
        """Infer the score from the list of known PSM scores."""
        # Get scores from first PSM
        with pepxml.read(str(self.filename)) as reader:
            for spectrum_query in reader:
                score_keys = spectrum_query["search_hit"][0]["search_score"].keys()
                break

        # Infer score name
        if not score_keys:
            logger.warning("No pepXML scores found.")
            return None
        else:
            for score in STANDARD_SEARCHENGINE_SCORES:  # Check for known scores
                if score in score_keys:
                    logger.debug(f"Using known pepXML score `{score}`.")
                    return score
            else:
                logger.warning(f"No known pepXML scores found. Defaulting to `{score_keys[0]}`.")
                return score_keys[0]  # Default to the first one if nothing found

    @staticmethod
    def _parse_peptidoform(peptide: str, modifications: List[dict], charge: Optional[int] = None):
        """Parse pepXML peptide to :py:class:`~psm_utils.peptidoform.Peptidoform`."""
        modifications_dict = defaultdict(list)
        n_term = []
        c_term = []
        for mod in modifications:
            mod_tag = proforma.process_tag_tokens(f"{mod['mass']:+}")
            if mod["position"] == 0:
                n_term.append(mod_tag)
            elif mod["position"] == len(peptide) + 1:
                c_term.append(mod_tag)
            else:
                modifications_dict[mod["position"]].append(mod_tag)

        sequence = [(aa, modifications_dict[i] or None) for i, aa in enumerate(peptide)]
        properties = {
            "n_term": n_term,
            "c_term": c_term,
            "charge_state": proforma.ChargeState(charge) if charge else None,
            "unlocalized_modifications": [],
            "labile_modifications": [],
            "fixed_modifications": [],
            "intervals": [],
            "isotopes": [],
            "group_ids": [],
        }
        return Peptidoform(proforma.ProForma(sequence, properties))

    def _parse_psm(self, spectrum_query: dict, search_hit: dict) ->PSM:
        """Parse pepXML PSM to :py:class:`~psm_utils.psm.PSM`."""
        """TODO: Implement this function"""
        # Get basic PSM information
        spectrum_id = spectrum_query["spectrum"]
        peptide = search_hit["peptide"]
        modifications = search_hit.get("modifications", [])
        charge = spectrum_query.get("assumed_charge")
    
        # Parse peptidoform
        peptidoform = self._parse_peptidoform(peptide, modifications, charge)
    
        # Get scores
        search_score = search_hit["search_score"]
        score = search_score[self.score_key] if self.score_key else None
    
        # Get additional metadata
        retention_time = spectrum_query.get("retention_time_sec")
        precursor_mz = spectrum_query.get("precursor_neutral_mass")
        if precursor_mz and charge:
            precursor_mz = mass_to_mz(precursor_mz, charge)
    
        # Create and return PSM object
        return PSM(
            peptidoform=peptidoform,
            spectrum_id=spectrum_id,
            run=None,  # Not available in pepXML
            collection=None,  # Not available in pepXML
            spectrum=None,  # Not available in pepXML
            retention_time=retention_time,
            precursor_mz=precursor_mz,
            charge=charge,
            score=score,
            qvalue=search_hit.get("analysis_result", [{}])[0].get("peptideprophet_result", {}).get("probability"),
            pep=None,  # Not directly available
            protein_list=search_hit.get("proteins", []),
            rank=search_hit.get("hit_rank"),
            source="pepXML",
            metadata={
                "search_engine": search_hit.get("search_engine"),
                "search_score": search_score,
            },
        )
