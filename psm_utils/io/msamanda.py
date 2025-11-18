"""Interface to MS Amanda CSV result files."""

from __future__ import annotations

import csv
import logging
import re
from itertools import compress
from pathlib import Path

import numpy as np

from psm_utils.exceptions import PSMUtilsException
from psm_utils.io._base_classes import ReaderBase
from psm_utils.psm import PSM, Peptidoform
from psm_utils.io._utils import set_csv_field_size_limit

set_csv_field_size_limit()

logger = logging.getLogger(__name__)


# Minimal set of required columns
REQUIRED_COLUMNS = [
    "Title",
    "Sequence",
    "Modifications",
    "Protein Accessions",
    "Amanda Score",
    "m/z",
    "Charge",
    "RT",
    "Filename",
    "Id",
]

# Potential rescoring features
RESCORING_FEATURES = [
    "number of missed cleavages",
    "number of residues",
    "number of considered fragment ions",
    "delta M",
    "avg MS2 error[ppm]",
    "assigned intensity fraction",
    "binom score",
    "Weighted Probability",
    "Nr of matched peaks",
]


class MSAmandaReader(ReaderBase):
    """Reader for psm_utils TSV format."""

    def __init__(self, filename: (str | Path), *args, **kwargs) -> None:
        """Initialize MS Amanda CSV reader."""
        super().__init__(filename, *args, **kwargs)
        self.filename = Path(filename)
        self._file_object = open(self.filename, "r")
        self._csv_reader = csv.DictReader(self._file_object, delimiter="\t")
        
        # Validate columns
        if not self._evaluate_columns(self._csv_reader.fieldnames):
            raise MSAmandaParsingError(
                f"Missing required columns in MS Amanda file. Required columns: {REQUIRED_COLUMNS}"
            )

    def __iter__(self):
        """Iterate over file and return PSMs one-by-one."""
        for row in self._csv_reader:
            try:
                yield self._get_peptide_spectrum_match(row)
            except Exception as e:
                logger.warning(f"Error parsing PSM: {e}. Skipping...")
                continue

    def _evaluate_columns(self, columns) -> bool:
        """Column evaluation for MS Amanda file."""
        return all(col in columns for col in REQUIRED_COLUMNS)

    def _get_peptide_spectrum_match(self, psm_dict: dict[str, str | float]) -> PSM:
        """Return a PSM object from MS Amanda CSV PSM file."""
        # Parse peptidoform
        peptidoform = self._parse_peptidoform(
            psm_dict["Sequence"],
            psm_dict["Modifications"],
            psm_dict["Charge"],
        )

        # Get rescoring features
        rescoring_features = {
            feature: float(psm_dict[feature])
            for feature in RESCORING_FEATURES
            if feature in psm_dict and psm_dict[feature]
        }

        # Create and return PSM object
        return PSM(
            peptidoform=peptidoform,
            spectrum_id=psm_dict["Title"],
            run=psm_dict["Filename"],
            precursor_mz=float(psm_dict["m/z"]),
            precursor_charge=int(psm_dict["Charge"]),
            retention_time=float(psm_dict["RT"]),
            protein_list=psm_dict["Protein Accessions"].split(";"),
            score=float(psm_dict["Amanda Score"]),
            psm_id=psm_dict["Id"],
            rescoring_features=rescoring_features,
            source="MSAmanda",
            provenance_data={"filename": str(self.filename)},
        )

    @staticmethod
    def _parse_peptidoform(seq, modifications, charge):
        """Parse MSAmanda sequence, modifications and charge to proforma sequence."""
        if not modifications or modifications == "null":
            return Peptidoform(f"{seq}/{charge}")
        
        # Process modifications
        mod_list = []
        for mod in modifications.split(";"):
            if not mod.strip():
                continue
            aa_pos, mod_name = mod.split("@")
            if aa_pos == "0":
                mod_list.append((0, f"[{mod_name}]"))
            else:
                mod_list.append((int(aa_pos), f"[{mod_name}]"))
        
        # Sort modifications by position
        mod_list.sort()
        
        # Build proforma string
        proforma = []
        for i, aa in enumerate(seq, 1):
            proforma.append(aa)
            # Add modifications at this position
            for pos, mod in mod_list:
                if pos == i:
                    proforma.append(mod)
        
        # Add N-term modification if exists
        for pos, mod in mod_list:
            if pos == 0:
                proforma.insert(0, mod)
        
        return Peptidoform(f"{''.join(proforma)}/{charge}")


class MSAmandaParsingError(PSMUtilsException):
    """Error while parsing MS Amanda CSV PSM file."""

    pass
