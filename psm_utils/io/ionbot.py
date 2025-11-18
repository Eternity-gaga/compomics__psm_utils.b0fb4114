"""
Interface with ionbot PSM files.

Currently only supports the ionbot.first.csv files.
"""

from __future__ import annotations

import csv
import re
from pathlib import Path
from typing import Dict, Iterable, Union

from psm_utils.io._base_classes import ReaderBase
from psm_utils.io.exceptions import PSMUtilsIOException
from psm_utils.peptidoform import Peptidoform
from psm_utils.psm import PSM
from psm_utils.psm_list import PSMList
from psm_utils.io._utils import set_csv_field_size_limit

set_csv_field_size_limit()

REQUIRED_COLUMNS = [
    "database_peptide",
    "modifications",
    "charge",
    "spectrum_title",
    "spectrum_file",
    "proteins",
    "observed_retention_time",
    "database",
    "psm_score",
    "q-value",
    "PEP",
]


class IonbotReader(ReaderBase):

    def __init__(self, filename: (str | Path), *args, **kwargs) ->None:
        """
        Reader for ``ionbot.first.csv`` PSM files.

        Parameters
        ----------
        filename: str, pathlib.Path
            Path to PSM file.

        Examples
        --------

        IonbotReader supports iteration:

        >>> from psm_utils.io.ionbot import IonbotReader
        >>> for psm in IonbotReader("ionbot.first.csv"):
        ...     print(psm.peptidoform.proforma)
        ACDEK
        AC[Carbamidomethyl]DEFGR
        [Acetyl]-AC[Carbamidomethyl]DEFGHIK

        Or a full file can be read at once into a :py:class:`psm_utils.psm_list.PSMList`
        object:

        >>> ionbot_reader = IonbotReader("ionbot.first.csv")
        >>> psm_list = ionbot_reader.read_file()

        """
        super().__init__(filename, *args, **kwargs)
        self.filename = Path(filename)

    def __iter__(self) ->Iterable[PSM]:
        """Iterate over file and return PSMs one-by-one."""
        with open(self.filename) as f:
            reader = csv.DictReader(f)
            
            # Check if required columns are present
            if not all(col in reader.fieldnames for col in REQUIRED_COLUMNS):
                raise PSMUtilsIOException(
                    f"Missing required columns in ionbot file. Required: {REQUIRED_COLUMNS}"
                )
            
            for row in reader:
                yield self._get_peptide_spectrum_match(row)

    def read_file(self) ->PSMList:
        """Read full PSM file into a PSMList object."""
        return PSMList(psm_list=list(self.__iter__()))

    def _get_peptide_spectrum_match(self, psm_dict: Dict[str, str | float]
        ) ->PSM:
        """Convert ionbot PSM dictionary to psm_utils PSM object."""
        try:
            peptidoform = self._parse_peptidoform(
                psm_dict["database_peptide"],
                psm_dict["modifications"],
                psm_dict["charge"],
            )
            
            return PSM(
                peptidoform=peptidoform,
                spectrum_id=psm_dict["spectrum_title"],
                run=psm_dict["spectrum_file"],
                is_decoy=psm_dict["database"].lower() == "decoy",
                score=float(psm_dict["psm_score"]),
                precursor_mz=None,  # Not available in ionbot file
                retention_time=float(psm_dict["observed_retention_time"]),
                protein_list=psm_dict["proteins"].split(";"),
                source="ionbot",
                qvalue=float(psm_dict["q-value"]),
                pep=float(psm_dict["PEP"]),
                provenance_data={"ionbot_score": psm_dict["psm_score"]},
            )
        except (KeyError, ValueError) as e:
            raise PSMUtilsIOException(f"Error parsing PSM: {str(e)}")

    @staticmethod
    def _parse_peptidoform(peptide: str, modifications: str, charge: Union[
        str, int]) ->Peptidoform:
        """Parse peptide, modifications, and charge to Peptidoform."""
        try:
            charge = int(charge)
            if modifications == "null":
                return Peptidoform(peptide + "/" + str(charge))
            
            # Parse modifications (format: "1|Carbamidomethyl;3|Oxidation")
            mod_list = []
            if modifications:
                for mod in modifications.split(";"):
                    pos, mod_name = mod.split("|")
                    pos = int(pos)
                    if pos == 0:
                        mod_list.append(f"[{mod_name}]-{peptide}")
                        peptide = ""  # N-term mod already added
                    else:
                        mod_list.append(f"{peptide[:pos]}[{mod_name}]{peptide[pos:]}")
                        peptide = peptide[:pos] + f"[{mod_name}]" + peptide[pos:]
            
            if mod_list:
                peptide = mod_list[-1]  # Use last modification state
            return Peptidoform(peptide + "/" + str(charge))
        except Exception as e:
            raise InvalidIonbotModificationError(
                f"Error parsing modifications: {str(e)}"
            )


class InvalidIonbotModificationError(PSMUtilsIOException):
    """Invalid Peptide Record modification."""

    pass
