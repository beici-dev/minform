# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 beici-dev
"""Mineral formula recalculation from electron microprobe analyses.

An electron microprobe returns oxide weight percentages. Turning those into a mineral formula
requires three decisions, and each one is a place where published tables quietly disagree:

1. **The normalisation basis.** Per formula unit on a fixed number of oxygens, or on a fixed number
   of cations. For amphiboles the choice is not cosmetic: normalising to 23 oxygens and normalising
   to 13 cations exclusive of Ca, Na and K give different Fe3+ estimates on the same analysis.

2. **How ferric iron is estimated.** The probe measures total iron. Splitting it needs either a
   charge-balance assumption, a stoichiometric constraint, or a separate measurement. Most published
   tables assume, and many do not say what they assumed.

3. **Site assignment.** Which cations go where, when the sites are not directly observable.

This module makes all three explicit and refuses to guess silently.
"""
from __future__ import annotations

from dataclasses import dataclass, field

# Molecular weights of the oxides, and the number of cations each supplies.
OXIDE = {
    "SiO2":  (60.084, {"Si": 1}),
    "TiO2":  (79.866, {"Ti": 1}),
    "Al2O3": (101.961, {"Al": 2}),
    "Cr2O3": (151.990, {"Cr": 2}),
    "Fe2O3": (159.688, {"Fe3": 2}),
    "FeO":   (71.844, {"Fe2": 1}),
    "MnO":   (70.937, {"Mn": 1}),
    "MgO":   (40.304, {"Mg": 1}),
    "CaO":   (56.077, {"Ca": 1}),
    "Na2O":  (61.979, {"Na": 2}),
    "K2O":   (94.196, {"K": 2}),
    "BaO":   (153.326, {"Ba": 1}),
    "NiO":   (74.693, {"Ni": 1}),
    "ZnO":   (81.379, {"Zn": 1}),
    "P2O5":  (141.944, {"P": 2}),
    "SO3":   (80.066, {"S": 1}),
    "SrO":   (103.619, {"Sr": 1}),
    "Rb2O":  (186.935, {"Rb": 2}),
    "ZrO2":  (123.218, {"Zr": 1}),
    "Nb2O5": (265.810, {"Nb": 2}),
    "Y2O3":  (225.810, {"Y": 2}),
    "V2O3":  (149.881, {"V": 2}),
    "CoO":   (74.933, {"Co": 1}),
    "Li2O":  (29.881, {"Li": 2}),
    "F":     (18.998, {"F": 1}),
    "Cl":    (35.453, {"Cl": 1}),
    "H2O":   (18.015, {"H": 2}),
}

# Cations per formula unit of oxide, used for the oxygen count.
OXYGENS = {
    "SiO2": 2, "TiO2": 2, "Al2O3": 3, "Cr2O3": 3, "Fe2O3": 3, "FeO": 1, "MnO": 1,
    "MgO": 1, "CaO": 1, "Na2O": 1, "K2O": 1, "BaO": 1, "NiO": 1, "ZnO": 1,
    "P2O5": 5, "SO3": 3, "SrO": 1, "Rb2O": 1, "ZrO2": 2, "Nb2O5": 5,
    "Y2O3": 3, "V2O3": 3, "CoO": 1, "Li2O": 1,
    "F": 0, "Cl": 0, "H2O": 1,
}


@dataclass
class Formula:
    """A recalculated mineral formula, with the basis that produced it."""
    apfu: dict[str, float]
    oxygens: float
    basis: str
    charge: float
    note: str = ""

    def __getitem__(self, key: str) -> float:
        return self.apfu.get(key, 0.0)

    def rounded(self, digits: int = 4) -> dict[str, float]:
        return {k: round(v, digits) for k, v in self.apfu.items() if v > 1e-4}

    def __repr__(self) -> str:
        body = " ".join(f"{k}{v:.3f}" for k, v in sorted(self.apfu.items()) if v > 1e-3)
        return f"Formula({self.basis}, charge {self.charge:+.3f}: {body})"


def _moles(analysis: dict[str, float]) -> dict[str, float]:
    """Weight percent oxide to moles of oxide."""
    return {k: v / OXIDE[k][0] for k, v in analysis.items()
            if k in OXIDE and v is not None and v > 0}


def cations(analysis: dict[str, float]) -> dict[str, float]:
    """Cations per 100 g of analysis, before any normalisation."""
    out: dict[str, float] = {}
    for oxide, moles in _moles(analysis).items():
        for element, count in OXIDE[oxide][1].items():
            out[element] = out.get(element, 0.0) + moles * count
    return out


def oxygen_count(analysis: dict[str, float]) -> float:
    """Oxygen atoms per 100 g, ignoring the halogens, which substitute for oxygen by charge."""
    return sum(moles * OXYGENS[oxide] for oxide, moles in _moles(analysis).items())


# Species that are not framework cations: halogens take anion sites and hydrogen belongs to the
# hydroxyl group. Counting either toward the structural cation total breaks the stoichiometric
# constraint that Droop's method depends on.
NON_CATION = ("F", "Cl", "H")

CATION_CHARGE = {
    "Si": 4, "Ti": 4, "Al": 3, "Cr": 3, "Fe3": 3, "Fe2": 2, "Mn": 2,
    "Mg": 2, "Ca": 2, "Na": 1, "K": 1, "Ba": 2, "Ni": 2, "Zn": 2, "H": 1,
    "P": 5, "S": 6, "Sr": 2, "Rb": 1, "Zr": 4, "Nb": 5, "Y": 3, "V": 3, "Co": 2, "Li": 1,
}


def cation_charge(apfu: dict[str, float]) -> float:
    """Sum of the positive charges in a formula."""
    return sum(CATION_CHARGE.get(k, 0.0) * v for k, v in apfu.items())


def charge(apfu: dict[str, float], n_oxygens: float) -> float:
    """Electrostatic imbalance: cation charge minus the charge the oxygens can accept.

    Zero means a balanced formula. A well-analysed mineral sits within about 0.05. Anything much
    larger means the analysis, the assumed oxidation state, or the normalisation basis is wrong,
    and the number is the single most useful diagnostic on the whole recalculated formula.
    """
    return cation_charge(apfu) - 2.0 * n_oxygens + apfu.get("F", 0.0) + apfu.get("Cl", 0.0)


def normalise_oxygens(analysis: dict[str, float], n_oxygens: float,
                      label: str = "") -> Formula:
    """Normalise cations so the formula contains ``n_oxygens`` oxygen atoms.

    This is the ordinary basis, and the one that needs no assumption beyond the oxygen count.
    Fluorine and chlorine are subtracted from the oxygen total when present, because they occupy
    oxygen sites.
    """
    cat = cations(analysis)
    halogens = cat.get("F", 0.0) + cat.get("Cl", 0.0)
    anions = oxygen_count(analysis) + halogens      # F and Cl occupy anion sites
    if anions <= 0:
        raise ValueError("analysis has no oxygen or halogen")
    scale = n_oxygens / anions
    apfu = {k: v * scale for k, v in cat.items()}
    return Formula(apfu=apfu, oxygens=n_oxygens, basis=label or f"{n_oxygens:g} (O,OH,F)",
                   charge=charge(apfu, n_oxygens))


def normalise_cations(analysis: dict[str, float], n_cations: float,
                      exclude: tuple[str, ...] = (), label: str = "") -> Formula:
    """Normalise so the formula contains ``n_cations`` cations, optionally excluding some.

    For amphiboles the conventional basis excludes calcium, sodium and potassium, which occupy the
    large sites and are not part of the structural backbone. Using this basis and the 23-oxygen
    basis on the same analysis gives different answers, which is why the basis is recorded.
    """
    cat = cations(analysis)
    skip = tuple(exclude) + NON_CATION
    total = sum(v for k, v in cat.items() if k not in skip)
    if total <= 0:
        raise ValueError("no cations to normalise onto")
    scale = n_cations / total
    apfu = {k: v * scale for k, v in cat.items()}
    excl = " excluding " + ", ".join(exclude) if exclude else ""
    halogens = cat.get("F", 0.0) + cat.get("Cl", 0.0)
    oxy = (oxygen_count(analysis) + halogens) * scale
    return Formula(apfu=apfu, oxygens=oxy,
                   basis=label or f"{n_cations:g} cations{excl}",
                   charge=charge(apfu, oxy))


def split_iron_cations(analysis: dict[str, float], n_cations: float,
                       exclude: tuple[str, ...] = ()) -> Formula:
    """Estimate ferric iron with the cation total held fixed rather than the oxygen total.

    For a fixed number of cations the Fe2 to Fe3 conversion does not change the scale, only the
    charge, so the search is over a single monotone function. This is what the 13eCNK amphibole
    basis does, and it is why that basis gives a different ferric estimate from the 23-oxygen
    basis on the same analysis.
    """
    fe2 = analysis.get("FeO", 0.0) or 0.0
    fe3 = analysis.get("Fe2O3", 0.0) or 0.0
    if fe3 > 0:
        return normalise_cations(analysis, n_cations, exclude=exclude)

    total_feo = fe2
    if total_feo <= 0:
        return normalise_cations(analysis, n_cations, exclude=exclude)

    n_fe = total_feo / OXIDE["FeO"][0]

    def build(x: float) -> Formula:
        trial = dict(analysis)
        trial.pop("FeO", None)
        trial.pop("Fe2O3", None)
        if (1.0 - x) > 0:
            trial["FeO"] = (1.0 - x) * n_fe * OXIDE["FeO"][0]
        if x > 0:
            trial["Fe2O3"] = (x * n_fe / 2.0) * OXIDE["Fe2O3"][0]
        return normalise_cations(trial, n_cations, exclude=exclude)

    lo, hi = 0.0, 1.0
    best = build(0.0)
    for _ in range(80):
        mid = (lo + hi) / 2.0
        f = build(mid)
        if abs(f.charge) < abs(best.charge):
            best = f
        if f.charge > 0:
            hi = mid
        else:
            lo = mid
    best.note = "ferric iron estimated by charge balance on a fixed cation total"
    return best


def _cations_from(analysis: dict[str, float], x: float, n_fe: float) -> dict[str, float]:
    """Rebuild an analysis with a fraction x of its iron as ferric."""
    trial = dict(analysis)
    trial.pop("FeO", None)
    trial.pop("Fe2O3", None)
    if (1.0 - x) > 0:
        trial["FeO"] = (1.0 - x) * n_fe * OXIDE["FeO"][0]
    if x > 0:
        trial["Fe2O3"] = (x * n_fe / 2.0) * OXIDE["Fe2O3"][0]
    return trial


def split_iron(analysis: dict[str, float], n_oxygens: float,
               ideal_cations: float) -> Formula:
    """Estimate ferric iron by Droop's method: the cation total must hit the stoichiometric value.

    The obvious approach, and the one this module originally took, is to adjust ferric iron until
    the formula balances in charge. It cannot work. On a fixed oxygen basis, rebuilding the oxides
    from the same total iron gives a composition that is charge neutral for every ferric fraction,
    because FeO and Fe2O3 are each internally balanced. The charge is zero everywhere, so the search
    has nothing to follow and the answer is decided by floating-point noise. A test that compared two
    such estimates passed on one Python version and failed on another for exactly that reason.

    Droop (1987) uses a constraint that is not degenerate. Ferrous iron supplies one cation per
    oxygen, ferric iron supplies two cations per three oxygens, so the cation total on a fixed
    oxygen basis falls monotonically as the ferric fraction rises. Setting that total to the ideal
    stoichiometric value gives a unique answer.

    Args:
        analysis: oxide weight percent, with total iron as FeO or as a given FeO/Fe2O3 split
        n_oxygens: the oxygen basis of the mineral
        ideal_cations: cations the formula should contain on that basis, excluding halogens

    Returns:
        Formula whose total charge is the residual imbalance, not an assumed zero.
    """
    fe2 = analysis.get("FeO", 0.0) or 0.0
    fe3 = analysis.get("Fe2O3", 0.0) or 0.0
    if fe3 > 0:
        return normalise_oxygens(analysis, n_oxygens,
                                 label=f"{n_oxygens:g} oxygens, iron as reported")

    n_fe = fe2 / OXIDE["FeO"][0]
    if n_fe <= 0:
        return normalise_oxygens(analysis, n_oxygens)

    def count(x: float) -> tuple[float, Formula]:
        f = normalise_oxygens(_cations_from(analysis, x, n_fe), n_oxygens)
        total = sum(v for k, v in f.apfu.items() if k not in NON_CATION)
        return total, f

    low_total, _ = count(1.0)      # all ferric: fewest cations
    high_total, _ = count(0.0)     # all ferrous: most cations

    if ideal_cations >= high_total:
        f = count(0.0)[1]
        f.note = (f"cation total {high_total:.3f} already at or below the ideal "
                  f"{ideal_cations:g}; no ferric iron required")
        return f
    if ideal_cations <= low_total:
        f = count(1.0)[1]
        f.note = (f"cation total {low_total:.3f} still above the ideal {ideal_cations:g} with all "
                  f"iron ferric; the analysis has a stoichiometric problem")
        return f

    lo, hi = 0.0, 1.0
    best = count(0.0)[1]
    for _ in range(80):
        mid = (lo + hi) / 2.0
        total, f = count(mid)
        if abs(total - ideal_cations) < abs(
                sum(v for k, v in best.apfu.items() if k not in NON_CATION) - ideal_cations):
            best = f
        if total > ideal_cations:
            lo = mid
        else:
            hi = mid
    best.note = (f"ferric iron from Droop cation balance, target {ideal_cations:g} cations "
                 f"on {n_oxygens:g} oxygens")
    return best


def ferric_from_oxygen(analysis: dict[str, float], n_cations: float,
                       exclude: tuple[str, ...], target_oxygens: float) -> Formula:
    """The same estimate reached from the cation side: normalise cations, solve for the oxygen total.

    This is the 13eCNK amphibole basis. Normalising to a fixed cation count and requiring the oxygen
    total to come out right is a different constraint from requiring the cation total on a fixed
    oxygen count, which is why the two bases disagree on the same analysis.
    """
    fe2 = analysis.get("FeO", 0.0) or 0.0
    fe3 = analysis.get("Fe2O3", 0.0) or 0.0
    if fe3 > 0:
        return normalise_cations(analysis, n_cations, exclude=exclude)

    n_fe = fe2 / OXIDE["FeO"][0]
    if n_fe <= 0:
        return normalise_cations(analysis, n_cations, exclude=exclude)

    def oxy(x: float) -> tuple[float, Formula]:
        f = normalise_cations(_cations_from(analysis, x, n_fe), n_cations, exclude=exclude)
        return f.oxygens, f

    lo, hi = 0.0, 1.0
    best = oxy(0.0)[1]
    for _ in range(80):
        mid = (lo + hi) / 2.0
        o, f = oxy(mid)
        if abs(o - target_oxygens) < abs(best.oxygens - target_oxygens):
            best = f
        # Oxygen per total Fe increases with the ferric fraction x. If the trial oxygen total is
        # above the target, the root is at a lower x, so keep the lower half [lo, mid].
        if o > target_oxygens:
            hi = mid
        else:
            lo = mid
    best.note = (f"ferric iron from the {n_cations:g}-cation normalisation, targeting "
                 f"{target_oxygens:g} oxygens")
    return best
