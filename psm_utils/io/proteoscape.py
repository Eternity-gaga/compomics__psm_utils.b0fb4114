"""Reader for ProteoScape Parquet files."""

import logging
import re
from pathlib import Path
from typing import Union

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

from psm_utils.psm import PSM
from psm_utils.psm_list import PSMList
from psm_utils.io._base_classes import ReaderBase
from psm_utils.io.exceptions import PSMUtilsIOException
from psm_utils.peptidoform import format_number_as_string

logger = logging.getLogger(__name__)

DECOY_PATTERN = re.compile(r"^Reverse_")


class ProteoScapeReader(ReaderBase):
    """Reader for ProteoScape Parquet files."""

    def __init__(
        self,
        filename: Union[str, Path],
        *args,
        **kwargs,
    ) -> None:
        """
        Reader for ProteoScape Parquet files.

        Parameters
        ----------
        filename: str, pathlib.Path
            Path to MSF file.

        """
        self.filename = filename

    def __len__(self):
        """Return number of PSMs in file."""
        return pq.read_metadata(self.filename).num_rows

    def __iter__(self):
        """Iterate over file and return PSMs one-by-one."""
        with pq.ParquetFile(self.filename) as reader:
            for batch in reader.iter_batches():
                for row in batch.to_pylist():
                    try:
                        yield _parse_entry(row)
                    except Exception as e:
                        raise PSMUtilsIOException(f"Error while parsing row {row}:\n{e}") from e

    @classmethod
    def from_dataframe(cls, dataframe: pd.DataFrame) -> PSMList:
        """Create a PSMList from a ProteoScape Pandas DataFrame."""
        return PSMList(
            psm_list=[
                cls._get_peptide_spectrum_match(cls(""), entry)
                for entry in dataframe.to_dict(orient="records")
            ]
        )


def _parse_peptidoform(stripped_peptide: str, ptms: np.ndarray,
    ptm_locations: np.ndarray, precursor_charge: int) ->str:
    """Parse peptide sequence and modifications to ProForma."""
    # Create a dictionary to store modifications at each position
    mod_dict = {}
    for ptm, loc in zip(ptms, ptm_locations):
        if loc not in mod_dict:
            mod_dict[loc] = []
        mod_dict[loc].append(ptm)
    
    # Build the ProForma string
    proforma = []
    for i, aa in enumerate(stripped_peptide, start=1):
        if i in mod_dict:
            # Add modifications for this position
            mods = mod_dict[i]
            if len(mods) == 1:
                proforma.append(f"{aa}[{mods[0]}]")
            else:
                proforma.append(f"{aa}[{'|'.join(mods)}]")
        else:
            proforma.append(aa)
    
    # Handle N-terminal modifications (position 0)
    if 0 in mod_dict:
        mods = mod_dict[0]
        if len(mods) == 1:
            proforma.insert(0, f"[{mods[0]}]-")
        else:
            proforma.insert(0, f"[{'|'.join(mods)}]-")
    
    # Handle C-terminal modifications (position len+1)
    c_term_pos = len(stripped_peptide) + 1
    if c_term_pos in mod_dict:
        mods = mod_dict[c_term_pos]
        if len(mods) == 1:
            proforma.append(f"-[{mods[0]}]")
        else:
            proforma.append(f"-[{'|'.join(mods)}]")
    
    # Combine the sequence and add charge state
    proforma_str = "".join(proforma)
    if precursor_charge != 0:
        proforma_str += f"/{precursor_charge}"
    
    return proforma_str


def _parse_entry(entry: dict) -> PSM:
    """Parse a single entry from ProteoScape Parquet file to PSM object."""
    return PSM(
        peptidoform=_parse_peptidoform(
            entry["stripped_peptide"],
            entry["ptms"],
            entry["ptm_locations"],
            entry["precursor_charge"],
        ),
        spectrum_id=entry["ms2_id"],
        run=entry.get("run", None),
        is_decoy=all(DECOY_PATTERN.match(p) for p in entry["locus_name"]),
        score=entry["x_corr_score"],
        precursor_mz=entry["precursor_mz"],
        retention_time=entry["rt"],
        ion_mobility=entry["ook0"],
        protein_list=list(entry["locus_name"]),
        rank=entry["rank"],
        source="ProteoScape",
        provenance_data={
            "candidate_id": str(entry["candidate_id"]),
            "ms2_id": str(entry["ms2_id"]),
            "parent_id": str(entry["parent_id"]),
        },
        metadata={
            "leading_aa": str(entry["leading_aa"]),
            "trailing_aa": str(entry["trailing_aa"]),
            "corrected_ook0": str(entry["corrected_ook0"]),
        },
        rescoring_features={
            "tims_score": float(entry["tims_score"]),
            "x_corr_score": float(entry["x_corr_score"]),
            "delta_cn_score": float(entry["delta_cn_score"]),
            "ppm_error": float(entry["ppm_error"]),
            "number_matched_ions": float(entry["number_matched_ions"]),
            "number_expected_ions": float(entry["number_expected_ions"]),
            "ion_proportion": float(entry["ion_proportion"]),
            "spectrum_total_ion_intensity": float(entry["spectrum_total_ion_intensity"]),
        },
    )
