"""Reader for Proteome Discoverer MSF PSM files."""

import logging
import re
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Tuple, Union

import pyteomics.proforma as proforma
from sqlalchemy import create_engine
from sqlalchemy.orm import sessionmaker

import psm_utils.io._pd_msf_tables as msf
from psm_utils import PSM, Peptidoform
from psm_utils.io._base_classes import ReaderBase

logger = logging.getLogger(__name__)

COMPATIBLE_VERSIONS = [79]


class MSFReader(ReaderBase):
    """Reader for Proteome Discoverer MSF files."""

    def __init__(self, filename: Union[str, Path], *args, **kwargs) -> None:
        """
        Reader for Proteome Discoverer MSF file.

        Parameters
        ----------
        filename: str, pathlib.Path
            Path to MSF file.

        """
        super().__init__(filename, *args, **kwargs)
        self.filename = Path(filename)
        self.engine = create_engine(f"sqlite:///{self.filename}")
        self.Session = sessionmaker(bind=self.engine)
        self.session = self.Session()
        self._check_version()
        
        # Cache for storing peptide information
        self._peptide_cache = {}
        self._decoy_peptide_cache = {}
        self._protein_cache = {}
        self._decoy_protein_cache = {}
        self._modification_cache = {}
        self._decoy_modification_cache = {}
        self._terminal_modification_cache = {}
        self._decoy_terminal_modification_cache = {}
        self._main_score_cache = {}
        self._decoy_main_score_cache = {}
        self._secondary_score_cache = {}
        self._decoy_secondary_score_cache = {}

    def __len__(self):
        """Return number of PSMs in file."""
        return (self.session.query(msf.Peptide).count() + 
                self.session.query(msf.DecoyPeptide).count())

    def __iter__(self):
        """Iterate over file and return PSMs one-by-one."""
        # First iterate through target peptides
        for peptide in self._iter_peptides(is_decoy=False):
            yield peptide
        
        # Then iterate through decoy peptides
        for peptide in self._iter_peptides(is_decoy=True):
            yield peptide

    def _check_version(self):
        """Check if MSF file version is compatible."""
        version = self.session.query(msf.FileInfo).first().Version
        if version not in COMPATIBLE_VERSIONS:
            raise ValueError(
                f"MSF file version {version} is not compatible. "
                f"Supported versions: {COMPATIBLE_VERSIONS}"
            )

    def _iter_peptides(self, is_decoy: bool):
        """Iterate over peptides in MSF file."""
        if is_decoy:
            query = self.session.query(msf.DecoyPeptide)
        else:
            query = self.session.query(msf.Peptide)
        
        for peptide in query:
            spectrum_header = (
                self.session.query(msf.SpectrumHeader)
                .filter(msf.SpectrumHeader.SpectrumID == peptide.SpectrumID)
                .first()
            )
            mass_peak = (
                self.session.query(msf.MassPeak)
                .filter(msf.MassPeak.MassPeakID == spectrum_header.MassPeakID)
                .first()
            )
            file_info = self.session.query(msf.FileInfo).first()
            
            entry = (peptide, spectrum_header, mass_peak, file_info)
            
            # Get modifications and other information
            modifications = self._get_modifications(is_decoy).get(peptide.PeptideID, [])
            terminal_modifications = self._get_terminal_modifications(is_decoy).get(peptide.PeptideID, [])
            protein_entries = self._get_protein_entries(is_decoy).get(peptide.PeptideID, [])
            main_score = self._get_main_score(is_decoy).get(peptide.PeptideID, (None, None))
            secondary_scores = self._get_secondary_scores(is_decoy).get(peptide.PeptideID, {})
            
            yield self._parse_entry(
                entry,
                modifications,
                terminal_modifications,
                protein_entries,
                main_score,
                secondary_scores,
                is_decoy
            )

    def _get_modifications(self, is_decoy: bool) -> Dict[int, List[Tuple[int, int]]]:
        """Get all modifications per peptide ID."""
        if is_decoy:
            if not self._decoy_modification_cache:
                query = self.session.query(msf.DecoyPeptideModification)
                for mod in query:
                    self._decoy_modification_cache.setdefault(mod.PeptideID, []).append(
                        (mod.Position, mod.UnimodID)
                    )
            return self._decoy_modification_cache
        else:
            if not self._modification_cache:
                query = self.session.query(msf.PeptideModification)
                for mod in query:
                    self._modification_cache.setdefault(mod.PeptideID, []).append(
                        (mod.Position, mod.UnimodID)
                    )
            return self._modification_cache

    def _get_terminal_modifications(self, is_decoy: bool) -> Dict[int, List[Tuple[int, int]]]:
        """Get terminal modifications for a peptide."""
        if is_decoy:
            if not self._decoy_terminal_modification_cache:
                query = self.session.query(msf.DecoyPeptideTerminalModification)
                for mod in query:
                    self._decoy_terminal_modification_cache.setdefault(mod.PeptideID, []).append(
                        (mod.PositionType, mod.UnimodID)
                    )
            return self._decoy_terminal_modification_cache
        else:
            if not self._terminal_modification_cache:
                query = self.session.query(msf.PeptideTerminalModification)
                for mod in query:
                    self._terminal_modification_cache.setdefault(mod.PeptideID, []).append(
                        (mod.PositionType, mod.UnimodID)
                    )
            return self._terminal_modification_cache

    def _get_protein_entries(self, is_decoy: bool) -> Dict[int, List[str]]:
        """Get protein descriptions for a peptide."""
        if is_decoy:
            if not self._decoy_protein_cache:
                query = self.session.query(msf.DecoyPeptideProteinMatch)
                for match in query:
                    protein = (
                        self.session.query(msf.DecoyProtein)
                        .filter(msf.DecoyProtein.ProteinID == match.ProteinID)
                        .first()
                    )
                    self._decoy_protein_cache.setdefault(match.PeptideID, []).append(
                        protein.Description
                    )
            return self._decoy_protein_cache
        else:
            if not self._protein_cache:
                query = self.session.query(msf.PeptideProteinMatch)
                for match in query:
                    protein = (
                        self.session.query(msf.Protein)
                        .filter(msf.Protein.ProteinID == match.ProteinID)
                        .first()
                    )
                    self._protein_cache.setdefault(match.PeptideID, []).append(
                        protein.Description
                    )
            return self._protein_cache

    def _get_main_score(self, is_decoy: bool) -> Dict[int, Tuple[float, str]]:
        """Get main score and its name for a peptide."""
        if is_decoy:
            if not self._decoy_main_score_cache:
                query = self.session.query(msf.DecoyPeptideScore)
                for score in query:
                    score_name = (
                        self.session.query(msf.ScoreType)
                        .filter(msf.ScoreType.ScoreTypeID == score.ScoreTypeID)
                        .first()
                    )
                    self._decoy_main_score_cache[score.PeptideID] = (
                        score.ScoreValue,
                        score_name.Name
                    )
            return self._decoy_main_score_cache
        else:
            if not self._main_score_cache:
                query = self.session.query(msf.PeptideScore)
                for score in query:
                    score_name = (
                        self.session.query(msf.ScoreType)
                        .filter(msf.ScoreType.ScoreTypeID == score.ScoreTypeID)
                        .first()
                    )
                    self._main_score_cache[score.PeptideID] = (
                        score.ScoreValue,
                        score_name.Name
                    )
            return self._main_score_cache

    def _get_secondary_scores(self, is_decoy: bool) -> Dict[int, Dict[str, float]]:
        """Get secondary scores and their names for a peptide."""
        if is_decoy:
            if not self._decoy_secondary_score_cache:
                query = self.session.query(msf.DecoyPeptideScore)
                for score in query:
                    score_name = (
                        self.session.query(msf.ScoreType)
                        .filter(msf.ScoreType.ScoreTypeID == score.ScoreTypeID)
                        .first()
                    )
                    self._decoy_secondary_score_cache.setdefault(score.PeptideID, {})[
                        score_name.Name
                    ] = score.ScoreValue
            return self._decoy_secondary_score_cache
        else:
            if not self._secondary_score_cache:
                query = self.session.query(msf.PeptideScore)
                for score in query:
                    score_name = (
                        self.session.query(msf.ScoreType)
                        .filter(msf.ScoreType.ScoreTypeID == score.ScoreTypeID)
                        .first()
                    )
                    self._secondary_score_cache.setdefault(score.PeptideID, {})[
                        score_name.Name
                    ] = score.ScoreValue
            return self._secondary_score_cache

    def _compile_peptidoform(self, sequence: str, charge: int,
            modifications: List[Tuple[int, int]], terminal_modifications: List[
            Tuple[int, int]]) -> Peptidoform:
        """
        Compile a peptidoform from a sequence, charge, and list of (terminal) modifications.

        Parameters
        ----------
        sequence
            The stripped sequence of the peptidoform.
        charge
            Precursor charge.
        modifications
            List of tuples of the form (position, unimod identifier).
        terminal_modifications
            List of tuples of the form (position type, unimod identifier).

        Notes
        -----
        The position type is either 1 (Any N-term), 2 (Any C-term), 3 (Protein N-term), or 4
        (Protein C-term). Position type 0 (Anywhere) should not be present in the
        terminal_modifications list.

        """
        # Create ProForma string
        proforma_str = sequence
        
        # Handle terminal modifications
        n_term_mods = []
        c_term_mods = []
        for pos_type, unimod_id in terminal_modifications:
            if pos_type in [1, 3]:  # N-terminal modifications
                n_term_mods.append(str(unimod_id))
            elif pos_type in [2, 4]:  # C-terminal modifications
                c_term_mods.append(str(unimod_id))
        
        if n_term_mods:
            proforma_str = f"[{','.join(n_term_mods)}]-{proforma_str}"
        if c_term_mods:
            proforma_str = f"{proforma_str}-[{','.join(c_term_mods)}]"
        
        # Handle internal modifications
        if modifications:
            mod_dict = defaultdict(list)
            for pos, unimod_id in modifications:
                mod_dict[pos].append(str(unimod_id))
            
            # Build modified sequence
            seq_list = list(proforma_str)
            for pos in sorted(mod_dict.keys(), reverse=True):
                if 0 < pos <= len(seq_list):
                    mods = mod_dict[pos]
                    seq_list.insert(pos, f"[{','.join(mods)}]")
            proforma_str = "".join(seq_list)
        
        return Peptidoform(proforma_str, charge=charge)

    def _parse_entry(self, entry: Tuple[msf.Peptide, msf.SpectrumHeader,
            msf.MassPeak, msf.FileInfo], modifications: List[Tuple[int, int]],
            terminal_modifications: List[Tuple[int, int]], protein_entries:
            List[str], main_score: Tuple[float, str], secondary_scores: Dict[
            str, float], is_decoy: bool) -> PSM:
        """Parse an entry from the MSF file."""
        peptide, spectrum_header, mass_peak, file_info = entry
        
        # Compile peptidoform
        peptidoform = self._compile_peptidoform(
            peptide.Sequence,
            mass_peak.Charge,
            modifications,
            terminal_modifications
        )
        
        # Create PSM object
        psm = PSM(
            peptidoform=peptidoform,
            spectrum_id=str(spectrum_header.SpectrumID),
            run=file_info.FileName,
            precursor_mz=mass_peak.Mass,
            rt=spectrum_header.RetentionTime,
            protein_list=protein_entries,
            spectrum=spectrum_header.ScanNumbers,
            score=main_score[0],
            score_type=main_score[1],
            qvalue=None,  # Will be calculated later
            pep=None,     # Will be calculated later
            is_decoy=is_decoy,
            retention_time=spectrum_header.RetentionTime,
            precursor_charge=mass_peak.Charge,
            source="ProteomeDiscoverer",
            provenance_data={
                "msf_filename": str(self.filename),
                "peptide_id": peptide.PeptideID,
                "spectrum_id": spectrum_header.SpectrumID,
                "secondary_scores": secondary_scores,
            },
        )
        
        return psm
