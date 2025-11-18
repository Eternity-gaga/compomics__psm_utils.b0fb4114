from __future__ import annotations

import re
from typing import Iterable, List, Sequence

import numpy as np
import pandas as pd
from pydantic import BaseModel
from pyteomics import auxiliary, proforma
from rich.pretty import pretty_repr

from psm_utils.psm import PSM


class PSMList(BaseModel):
    """Data class representing a list of PSMs."""
    psm_list: List[PSM]

    def __init__(__pydantic_self__, **data) -> None:
        super().__init__(**data)

    def __rich_repr__(self):
        yield "psm_list", self.psm_list

    def __repr__(self):
        return f"PSMList(psm_list={self.psm_list!r})"

    def __str__(self):
        return f"PSMList with {len(self)} PSMs"

    def __add__(self, other):
        if not isinstance(other, PSMList):
            raise TypeError("Can only add PSMList to PSMList")
        return PSMList(psm_list=self.psm_list + other.psm_list)

    def __iter__(self) -> Iterable[PSM]:
        return iter(self.psm_list)

    def __len__(self) -> int:
        return len(self.psm_list)

    def __getitem__(self, item) -> (PSM | list[PSM]):
        if isinstance(item, str):
            return np.array([getattr(psm, item) for psm in self.psm_list])
        elif isinstance(item, (int, slice)):
            return self.psm_list[item]
        elif isinstance(item, (list, tuple, np.ndarray)):
            return [self.psm_list[i] for i in item]
        else:
            raise TypeError(f"Invalid index type: {type(item)}")

    def __setitem__(self, item, values: Sequence) -> None:
        if isinstance(item, str):
            for psm, value in zip(self.psm_list, values):
                setattr(psm, item, value)
        else:
            self.psm_list[item] = values

    @property
    def collections(self) -> list:
        return list({psm.collection for psm in self.psm_list if psm.collection is not None})

    @property
    def runs(self) -> list:
        return list({psm.run for psm in self.psm_list if psm.run is not None})

    def append(self, psm: PSM) -> None:
        self.psm_list.append(psm)

    def extend(self, psm_list: PSMList) -> None:
        self.psm_list.extend(psm_list.psm_list)

    def get_psm_dict(self):
        psm_dict = {}
        for psm in self.psm_list:
            if psm.collection not in psm_dict:
                psm_dict[psm.collection] = {}
            if psm.run not in psm_dict[psm.collection]:
                psm_dict[psm.collection][psm.run] = {}
            psm_dict[psm.collection][psm.run][psm.spectrum_id] = psm
        return psm_dict

    def set_ranks(self, lower_score_better: bool = False):
        for collection in self.collections:
            for run in self.runs:
                psms = [psm for psm in self.psm_list 
                       if psm.collection == collection and psm.run == run]
                psms_sorted = sorted(
                    psms, 
                    key=lambda x: x.score, 
                    reverse=not lower_score_better
                )
                for rank, psm in enumerate(psms_sorted, 1):
                    psm.rank = rank

    def get_rank1_psms(self, *args, **kwargs) -> PSMList:
        if any(psm.rank is None for psm in self.psm_list):
            self.set_ranks(*args, **kwargs)
        return PSMList(psm_list=[psm for psm in self.psm_list if psm.rank == 1])

    def find_decoys(self, decoy_pattern: str) -> None:
        pattern = re.compile(decoy_pattern)
        for psm in self.psm_list:
            if psm.protein_list:
                psm.is_decoy = all(
                    pattern.search(protein) is not None 
                    for protein in psm.protein_list
                )

    def calculate_qvalues(self, reverse: bool = True, **kwargs) -> None:
        scores = np.array([psm.score for psm in self.psm_list])
        is_decoy = np.array([psm.is_decoy for psm in self.psm_list])
        qvalues = auxiliary.qvalues(scores, is_decoy, reverse=reverse, **kwargs)
        for psm, qvalue in zip(self.psm_list, qvalues):
            psm.qvalue = qvalue

    def rename_modifications(self, mapping: dict[str, str]) -> None:
        for psm in self.psm_list:
            psm.peptidoform.rename_modifications(mapping)

    def add_fixed_modifications(self, modification_rules: (list[tuple[str, list[str]]] | dict[str, list[str]])):
        if isinstance(modification_rules, dict):
            modification_rules = list(modification_rules.items())
        for psm in self.psm_list:
            psm.peptidoform.add_fixed_modifications(modification_rules)

    def apply_fixed_modifications(self):
        for psm in self.psm_list:
            psm.peptidoform.apply_fixed_modifications()

    def to_dataframe(self) -> pd.DataFrame:
        return pd.DataFrame([psm.dict() for psm in self.psm_list])


def _is_iterable_of_bools(obj):
    try:
        if all(isinstance(x, (bool, np.bool_)) for x in obj):
            return True
        else:
            return False
    except (TypeError, ValueError):
        return False


def _is_iterable_of_ints(obj):
    try:
        if not all(isinstance(x, (int, np.integer)) for x in obj):
            return False
        else:
            return True
    except (TypeError, ValueError):
        return False


def _is_iterable_of_strings(obj):
    try:
        if not all(isinstance(x, str) for x in obj):
            return False
        else:
            return True
    except (TypeError, ValueError):
        return False
