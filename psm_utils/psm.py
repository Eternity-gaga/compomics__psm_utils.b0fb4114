from __future__ import annotations

from typing import Any, Dict, List, Optional, Union

from pydantic import ConfigDict, BaseModel

from psm_utils.peptidoform import Peptidoform


class PSM(BaseModel):
    """Data class representing a peptide-spectrum match (PSM)."""

    peptidoform: Union[Peptidoform, str]
    spectrum_id: Union[str]
    run: Optional[str] = None
    collection: Optional[str] = None
    spectrum: Optional[Any] = None
    is_decoy: Optional[bool] = None
    score: Optional[float] = None
    qvalue: Optional[float] = None
    pep: Optional[float] = None
    precursor_mz: Optional[float] = None
    retention_time: Optional[float] = None
    ion_mobility: Optional[float] = None
    protein_list: Optional[List[str]] = None
    rank: Optional[int] = None
    source: Optional[str] = None
    provenance_data: Optional[Dict[str, str]] = dict()
    metadata: Optional[Dict[str, str]] = dict()
    rescoring_features: Optional[Dict[str, float]] = dict()
    model_config = ConfigDict(arbitrary_types_allowed=True, coerce_numbers_to_str=True)

    def __init__(self, **data):
        super().__init__(**data)
        if isinstance(self.peptidoform, str):
            self.peptidoform = Peptidoform(self.peptidoform)
        elif not isinstance(self.peptidoform, Peptidoform):
            raise TypeError(
                f"Peptidoform or str expected for `peptidoform`, not `{type(self.peptidoform)}`."
            )

    def __getitem__(self, item) -> any:
        return getattr(self, item)

    def __setitem__(self, item, value: any) -> None:
        setattr(self, item, value)

    @property
    def precursor_mz_error(self) -> float:
        """Difference between observed and theoretical m/z in Da."""
        theoretical_mz = self.peptidoform.theoretical_mz
        return self.precursor_mz - theoretical_mz

    def get_precursor_charge(self) -> int:
        """Precursor charge, as embedded in :py:attr:`PSM.peptidoform`."""
        return self.peptidoform.precursor_charge

    def get_usi(self, as_url=False) -> str:
        usi = f"mzspec:{self.collection}:{self.run}:scan:{str(self.spectrum_id).replace(' ', '')}:{self.peptidoform}"
        if as_url:
            usi = "http://proteomecentral.proteomexchange.org/usi/?usi=" + usi
        return usi
