"""
Reader and writer for the FlashLFQ generic TSV format.

See the `FlashLFQ documentation <https://github.com/smith-chem-wisc/FlashLFQ/wiki/Identification-Input-Formats>`_
for more information on the format.

Notes
-----
- The FlashLFQ format does not contain the actual spectrum identifier. When reading a FlashLFQ
  file, the spectrum identifier is set to the row number in the file.
- The FlashLFQ format does not contain the precursor m/z, but the theoretical monoisotopic mass.
  This value is not read into the PSM object, but can be calculated from the peptidoform.
- To read from a FlashLFQ file, the ``Full Sequence`` column is expected to contain a ProForma v2
  compatible peptidoform notation.

"""

from __future__ import annotations

import csv
import logging
from pathlib import Path
from typing import Optional, Union

import numpy as np

from psm_utils.io._base_classes import ReaderBase, WriterBase
from psm_utils.io._utils import set_csv_field_size_limit
from psm_utils.io.exceptions import PSMUtilsIOException
from psm_utils.psm import PSM
from psm_utils.psm_list import PSMList

set_csv_field_size_limit()

LOGGER = logging.getLogger(__name__)


class FlashLFQReader(ReaderBase):
    """Reader for FlashLFQ TSV format."""

    required_columns = ["Full Sequence", "Precursor Charge"]

    def __iter__(self):
        """Iterate over file and return PSMs one-by-one."""
        with open(self.filename, "rt") as open_file:
            reader = csv.DictReader(open_file, delimiter="\t")
            if not all(col in reader.fieldnames for col in self.required_columns):
                raise PSMUtilsIOException(
                    f"FlashLFQ TSV file must contain the following columns: {self.required_columns}"
                )
            for i, row in enumerate(reader):
                yield self._parse_entry(row, spectrum_id=str(i))

    def _parse_entry(self, entry: dict, spectrum_id) -> PSM:
        """Parse single FlashLFQ TSV entry to :py:class:`~psm_utils.psm.PSM`."""
        # Replace empty strings with None
        entry = {k: v if v else None for k, v in entry.items()}

        # Parse entry
        return PSM(
            peptidoform=f"{entry['Full Sequence']}/{entry['Precursor Charge']}",
            spectrum_id=spectrum_id,
            run=entry.get("File Name"),
            retention_time=entry.get("Scan Retention Time"),
            protein_list=self._parse_protein_list(entry.get("Protein Accession")),
        )

    @staticmethod
    def _parse_protein_list(protein_accession: Optional[str]) -> list[str]:
        """Parse protein list string to list of protein accessions."""
        if not protein_accession:
            return []
        elif ";" in protein_accession:  # Docs define separator as semicolon
            return protein_accession.split(";")
        elif "|" in protein_accession:  # Example file uses pipe
            return protein_accession.split("|")
        else:
            return [protein_accession]  # Single protein


class FlashLFQWriter(WriterBase):
    """Reader for FlashLFQ TSV format."""

    def __init__(self, filename: Union[str, Path], *args, fdr_threshold:
        float=0.01, only_targets: bool=True, **kwargs):
        """
        Reader for psm_utils TSV format.

        Parameters
        ----------
        filename
            Path to PSM file.
        fdr_threshold
            FDR threshold for filtering PSMs.
        only_targets
            If True, only target PSMs are written to file. If False, both target and decoy PSMs
            are written.

        """
        super().__init__(filename, *args, **kwargs)
        self.filename = Path(filename)
        self.fdr_threshold = fdr_threshold
        self.only_targets = only_targets
        self._file_handle = None
        self._writer = None

    def __enter__(self) -> FlashLFQWriter:
        """Open file for writing and return writer object."""
        self._file_handle = open(self.filename, "w", newline="")
        self._writer = csv.DictWriter(
            self._file_handle,
            fieldnames=[
                "File Name",
                "Scan Retention Time",
                "Full Sequence",
                "Precursor Charge",
                "Protein Accession",
            ],
            delimiter="\t",
        )
        self._writer.writeheader()
        return self

    def __exit__(self, *args, **kwargs) -> None:
        """Close file handle."""
        if self._file_handle:
            self._file_handle.close()

    def write_psm(self, psm: PSM):
        """
        Write a single PSM to new or existing PSM file.

        Parameters
        ----------
        psm
            PSM object to write.

        """
        if not self._writer:
            raise PSMUtilsIOException("Writer not initialized. Use context manager.")
        if self.only_targets and psm.is_decoy:
            return
        if psm.qvalue and psm.qvalue > self.fdr_threshold:
            return
        self._writer.writerow(self._psm_to_entry(psm))

    def write_file(self, psm_list: PSMList):
        """
        Write an entire PSMList to a new PSM file.

        Parameters
        ----------
        psm_list
            PSMList object to write to file.

        """
        with self:
            for psm in psm_list:
                self.write_psm(psm)

    @staticmethod
    def _psm_to_entry(psm: PSM) -> dict:
        """Convert :py:class:`~psm_utils.psm.PSM` to FlashLFQ TSV entry."""
        entry = {
            "File Name": psm.run,
            "Scan Retention Time": str(psm.retention_time) if psm.retention_time else None,
            "Full Sequence": psm.peptidoform.sequence,
            "Precursor Charge": str(psm.peptidoform.precursor_charge),
            "Protein Accession": ";".join(psm.protein_list) if psm.protein_list else None,
        }
        return {k: v for k, v in entry.items() if v is not None}
