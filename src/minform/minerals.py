# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 beici-dev
"""Mineral-specific normalisation and end-member calculation.

Each mineral is a set of stoichiometric constraints. Choosing the wrong constraints produces a
formula that balances and is meaningless, so each function here names the basis it uses and the
assumption it makes about iron.

All of them take an oxide weight percent dict and return a Formula, so a table of analyses can be
processed without special-casing.
"""
from __future__ import annotations

from .core import (Formula, ferric_from_oxygen, normalise_cations, normalise_oxygens,
                   split_iron)


def feldspar(analysis: dict[str, float]) -> tuple[Formula, dict[str, float]]:
    """Alkali feldspar to plagioclase. Basis: 8 oxygens, 5 cations.

    Ferric iron is assumed absent: feldspar should not contain it, and an analysis that requires
    it has a problem worth seeing rather than smoothing over.
    """
    f = normalise_oxygens(analysis, 8.0, label="8 oxygens (feldspar)")
    na, ca, k = f["Na"], f["Ca"], f["K"]
    total = na + ca + k
    ends = {"Or": 100 * k / total, "Ab": 100 * na / total, "An": 100 * ca / total} if total else {}
    return f, ends


def pyroxene(analysis: dict[str, float]) -> tuple[Formula, dict[str, float]]:
    """Basis: 6 oxygens, 4 cations. Ferric iron by charge balance.

    Wollastonite, enstatite and ferrosilite are reported from the M2-site cations, which is the
    convention for Ca-Mg-Fe pyroxenes. Manganese goes with iron, as is usual in this context.
    """
    f = split_iron(analysis, 6.0, ideal_cations=4.0)
    ca, mg, fe2 = f["Ca"], f["Mg"], f["Fe2"] + f["Mn"]
    total = ca + mg + fe2
    ends = {"Wo": 100 * ca / total, "En": 100 * mg / total, "Fs": 100 * fe2 / total} if total else {}
    return f, ends


def olivine(analysis: dict[str, float]) -> tuple[Formula, dict[str, float]]:
    """Basis: 4 oxygens, 3 cations. Forsterite content from Mg over Mg plus ferrous iron."""
    f = normalise_oxygens(analysis, 4.0, label="4 oxygens (olivine)")
    mg, fe2 = f["Mg"], f["Fe2"] + f["Mn"]
    total = mg + fe2
    ends = {"Fo": 100 * mg / total, "Fa": 100 * fe2 / total} if total else {}
    return f, ends


def garnet(analysis: dict[str, float]) -> tuple[Formula, dict[str, float]]:
    """Basis: 12 oxygens, 8 cations.

    End members follow the usual convention: almandine and pyrope from divalent iron and magnesium
    on the X site, andradite from ferric iron, grossular from the calcium that ferric iron does not
    consume, spessartine from manganese.
    """
    f = split_iron(analysis, 12.0, ideal_cations=8.0)
    fe2, mg, mn, ca, fe3 = f["Fe2"], f["Mg"], f["Mn"], f["Ca"], f["Fe3"]
    andr = fe3                      # andradite takes one Fe3 per formula unit of the 3-cation X site
    gross = max(ca - (3.0 - fe3) * 0 + 0, 0.0)
    gross = max(ca - fe3, 0.0)      # each Fe3 replaces one Ca in grossular
    total = fe2 + mg + mn + gross + andr
    if total <= 0:
        return f, {}
    ends = {
        "Alm": 100 * fe2 / total, "Prp": 100 * mg / total, "Sps": 100 * mn / total,
        "Grs": 100 * gross / total, "And": 100 * andr / total,
    }
    return f, ends


def _amphibole_anions(analysis: dict[str, float]) -> float:
    """The anion total for an amphibole formula unit.

    A complete amphibole runs A(0-1) B2 C5 T8 O22 (OH,F)2, which is 24 anions when the hydroxyl is
    counted. Older analyses rarely report H2O, and the literature convention for those is 23 anions,
    which assumes one hydroxyl group rather than two. Using 23 on an analysis that does report water
    halved the hydroxyl and produced cation totals near 16 - a formula that is not an amphibole.

    So the basis is chosen from the analysis rather than imposed on it, and the choice is recorded in
    the returned Formula.
    """
    has_water = bool(analysis.get("H2O"))
    has_halogen = bool(analysis.get("F") or analysis.get("Cl"))
    return 24.0 if (has_water or has_halogen) else 23.0


def amphibole(analysis: dict[str, float], basis: str = "13eCNK") -> tuple[Formula, dict[str, float]]:
    """Amphibole on the basis recommended by Leake et al. (1997).

    Two bases are offered because they disagree, and the disagreement is the point:

    * ``13eCNK`` normalises to 13 cations excluding Ca, Na and K. This is the IMA recommendation
      because it does not force ferric iron to absorb analytical error.
    * ``23O`` normalises to 23 oxygens. It is easier, older, and systematically overestimates Fe3+
      on analyses where the cation total is imperfect.

    Reported: Mg number, the tetrahedral aluminium, and the A-site occupancy, which together cover
    the ordinary hornblende-to-actinolite range.
    """
    anions = _amphibole_anions(analysis)
    if basis == "13eCNK":
        f = ferric_from_oxygen(analysis, 13.0, exclude=("Ca", "Na", "K"), target_oxygens=anions)
        f.basis = f"13 cations excluding Ca, Na, K (Leake 1997), {anions:g} (O,OH,F)"
    elif basis in ("23O", "24O"):
        f = split_iron(analysis, anions, ideal_cations=15.0)
        f.basis = f"{anions:g} (O,OH,F)"
    else:
        raise ValueError(f"unknown amphibole basis: {basis}")

    si = f["Si"]
    al_total = f["Al"]
    al_iv = max(0.0, 8.0 - si)          # the T site holds eight cations
    mg = f["Mg"]
    fe2 = f["Fe2"] + f["Mn"]
    mg_number = 100 * mg / (mg + fe2) if (mg + fe2) > 0 else float("nan")
    a_site = max(0.0, f["Na"] + f["K"] - 2.0)   # the B site holds two, the rest goes to A
    return f, {"Mg#": mg_number, "Al_iv": al_iv, "A_site": a_site, "Fe3": f["Fe3"]}
