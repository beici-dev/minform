# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 beici-dev
"""Mineral formula recalculation from electron microprobe analyses.

    from minform import feldspar, pyroxene, olivine, garnet, amphibole

    formula, end_members = pyroxene({"SiO2": 52.0, "MgO": 17.0, "CaO": 24.0, "FeO": 5.0})

Every function returns the recalculated formula together with the end-member proportions, and
records the normalisation basis it used, because the basis changes the answer.
"""
from .core import (
    Formula,
    cations,
    cation_charge,
    charge,
    normalise_cations,
    normalise_oxygens,
    oxygen_count,
    split_iron,
)
from .minerals import amphibole, feldspar, garnet, olivine, pyroxene

__version__ = "0.1.0"
__all__ = [
    "Formula", "cations", "cation_charge", "charge", "normalise_cations", "normalise_oxygens",
    "oxygen_count", "split_iron", "feldspar", "pyroxene", "olivine", "garnet", "amphibole",
]
