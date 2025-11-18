"""Interface to MaxQuant msms.txt PSM files."""

from __future__ import annotations

import csv
import logging
import re
from itertools import compress
from pathlib import Path

import numpy as np

from psm_utils.exceptions import PSMUtilsException
from psm_utils.io._base_classes import ReaderBase
from psm_utils.peptidoform import Peptidoform
from psm_utils.psm import PSM
from psm_utils.io._utils import set_csv_field_size_limit

set_csv_field_size_limit()

logger = logging.getLogger(__name__)

MSMS_REQUIRED_COLUMNS = [
    "Raw file",
    "Scan number",
    "Charge",
    "Modified sequence",
    "Proteins",
    "m/z",
    "Reverse",
    "Retention time",
    "PEP",
    "Score",
]


class MSMSReader(ReaderBase):
    """Reader for MaxQuant msms.txt PSM files."""

    def __init__(self, filename: (str | Path), *args, **kwargs) ->None:
        """
        Reader for MaxQuant msms.txt PSM files.

        Parameters
        ----------
        filename: str, pathlib.Path
            Path to PSM file.
        decoy_prefix: str, optional
            Protein name prefix used to denote decoy protein entries. Default:
            ``"DECOY_"``.

        Examples
        --------
        :py:class:`MSMSReader` supports iteration:

        >>> from psm_utils.io.maxquant import MSMSReader
        >>> for psm in MSMSReader("msms.txt"):
        ...     print(psm.peptidoform.proforma)
        WFEELSK
        NDVPLVGGK
        GANLGEMTNAGIPVPPGFC[+57.022]VTAEAYK
        ...

        Or a full file can be read at once into a
        :py:class:`~psm_utils.psm_list.PSMList` object:

        >>> reader = MSMSReader("msms.txt")
        >>> psm_list = reader.read_file()

        """
        super().__init__(filename, *args, **kwargs)
        self.filename = Path(filename)
        self.decoy_prefix = kwargs.get("decoy_prefix", "DECOY_")
        self._validate_msms()

    def __iter__(self):
        """Iterate over file and return PSMs one-by-one"""
        with open(self.filename) as f:
            reader = csv.DictReader(f, delimiter="\t")
            for row in reader:
                try:
                    yield self._get_peptide_spectrum_match(row)
                except (KeyError, ValueError) as e:
                    logger.warning(f"Skipping malformed PSM: {e}")
                    continue

    def _validate_msms(self) ->None:
        """Validate msms file has required columns."""
        with open(self.filename) as f:
            reader = csv.DictReader(f, delimiter="\t")
            if not self._evaluate_columns(reader.fieldnames):
                raise MSMSParsingError(
                    f"Required columns not found in msms file. Required columns: "
                    f"{MSMS_REQUIRED_COLUMNS}"
                )

    @staticmethod
    def _evaluate_columns(columns) ->bool:
        """Case insensitive column evaluation msms file."""
        if columns is None:
            return False
        lower_columns = [col.lower() for col in columns]
        return all(
            required_col.lower() in lower_columns for required_col in MSMS_REQUIRED_COLUMNS
        )

    def _get_peptide_spectrum_match(self, psm_dict: dict[str, str | float]
        ) ->PSM:
        """Return a PSM object from MaxQuant msms.txt PSM file."""
        is_decoy = any(
            protein.startswith(self.decoy_prefix)
            for protein in psm_dict["Proteins"].split(";")
        )

        return PSM(
            peptidoform=self._parse_peptidoform(
                psm_dict["Modified sequence"],
                int(psm_dict["Charge"]),
            ),
            spectrum_id=psm_dict["Scan number"],
            run=psm_dict["Raw file"],
            is_decoy=is_decoy,
            score=float(psm_dict["Score"]),
            precursor_mz=float(psm_dict["m/z"]),
            retention_time=float(psm_dict["Retention time"]),
            protein_list=psm_dict["Proteins"].split(";"),
            source="maxquant",
            metadata={
                "pep": float(psm_dict["PEP"]),
                "reverse": psm_dict["Reverse"],
            },
        )

    @staticmethod
    def _parse_peptidoform(modified_seq: str, charge: int) ->Peptidoform:
        """Parse modified sequence to :py:class:`~psm_utils.peptidoform.Peptidoform`."""
        # Remove _ from termini if present
        if modified_seq.startswith("_"):
            modified_seq = modified_seq[1:]
        if modified_seq.endswith("_"):
            modified_seq = modified_seq[:-1]
        
        # Convert MaxQuant modifications to ProForma
        modified_seq = re.sub(r"\(([^)]+)\)", r"[\1]", modified_seq)
        
        return Peptidoform(modified_seq + f"/{charge}")


class MSMSParsingError(PSMUtilsException):
    """Error while parsing MaxQuant msms.txt PSM file."""
