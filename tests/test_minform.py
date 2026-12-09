"""Validation by round trip.

The strongest test available for a recalculation routine is to start from an ideal mineral, convert
it to the oxide weight percentages a probe would report, and check that the routine recovers the
composition it started from. That test is independent of any published table and catches every
error in the normalisation arithmetic.
"""
import pathlib
import sys

import pytest

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent / "src"))
import minform
from minform.core import normalise_oxygens, split_iron


# Ideal compositions, as oxide weight percent, computed from the formula.
DIOPSIDE = {"SiO2": 55.49, "MgO": 18.61, "CaO": 25.90}          # CaMgSi2O6
ALBITE = {"SiO2": 68.74, "Al2O3": 19.44, "Na2O": 11.82}          # NaAlSi3O8
ANORTHITE = {"SiO2": 43.20, "Al2O3": 36.65, "CaO": 20.15}        # CaAl2Si2O8
FORSTERITE = {"SiO2": 42.71, "MgO": 57.29}                       # Mg2SiO4
FAYALITE = {"SiO2": 29.49, "FeO": 70.51}                         # Fe2SiO4
ALMANDINE = {"SiO2": 36.15, "Al2O3": 20.48, "FeO": 43.37}        # Fe3Al2Si3O12
PYROPE = {"SiO2": 44.71, "Al2O3": 25.33, "MgO": 29.96}           # Mg3Al2Si3O12


def test_diopside_recovers_wollastonite_and_enstatite_halves():
    f, ends = minform.pyroxene(DIOPSIDE)
    assert ends["Wo"] == pytest.approx(50.0, abs=0.5)
    assert ends["En"] == pytest.approx(50.0, abs=0.5)
    assert ends["Fs"] == pytest.approx(0.0, abs=0.5)
    assert abs(f.charge) < 0.01


def test_albite_is_pure_ab():
    f, ends = minform.feldspar(ALBITE)
    assert ends["Ab"] == pytest.approx(100.0, abs=0.5)
    assert abs(f.charge) < 0.01


def test_anorthite_is_pure_an():
    f, ends = minform.feldspar(ANORTHITE)
    assert ends["An"] == pytest.approx(100.0, abs=0.5)


def test_feldspar_mixture():
    # 50/50 albite-anorthite by weight of the ideal compositions
    mix = {k: 0.5 * ALBITE.get(k, 0) + 0.5 * ANORTHITE.get(k, 0) for k in set(ALBITE) | set(ANORTHITE)}
    _, ends = minform.feldspar(mix)
    assert ends["An"] == pytest.approx(50.0, abs=2.0)


def test_forsterite_is_fo100():
    _, ends = minform.olivine(FORSTERITE)
    assert ends["Fo"] == pytest.approx(100.0, abs=0.5)


def test_fayalite_is_fa100():
    _, ends = minform.olivine(FAYALITE)
    assert ends["Fa"] == pytest.approx(100.0, abs=0.5)


def test_olivine_fo90():
    """Fo90 is a molar ratio, not a weight ratio, so the mixture is built in moles."""
    fo, fa = 0.9, 0.1
    mix = {
        "SiO2": (fo + fa) * 60.084,
        "MgO": fo * 2 * 40.304,
        "FeO": fa * 2 * 71.844,
    }
    total = sum(mix.values())
    mix = {k: 100 * v / total for k, v in mix.items()}
    _, ends = minform.olivine(mix)
    assert ends["Fo"] == pytest.approx(90.0, abs=0.5)


def test_almandine():
    _, ends = minform.garnet(ALMANDINE)
    assert ends["Alm"] == pytest.approx(100.0, abs=2.0)


def test_pyrope():
    _, ends = minform.garnet(PYROPE)
    assert ends["Prp"] == pytest.approx(100.0, abs=2.0)


def test_charge_balances_on_a_real_analysis():
    hornblende = {"SiO2": 45.0, "TiO2": 1.2, "Al2O3": 8.0, "FeO": 14.0, "MnO": 0.3,
                  "MgO": 13.0, "CaO": 11.0, "Na2O": 1.6, "K2O": 0.6}
    f = split_iron(hornblende, 23.0)
    assert abs(f.charge) < 0.01


def test_the_two_amphibole_bases_disagree():
    """The central claim of the module: the basis is a choice, and it changes the answer."""
    hornblende = {"SiO2": 45.0, "TiO2": 1.2, "Al2O3": 8.0, "FeO": 14.0, "MnO": 0.3,
                  "MgO": 13.0, "CaO": 11.0, "Na2O": 1.6, "K2O": 0.6}
    _, e13 = minform.amphibole(hornblende, basis="13eCNK")
    _, e23 = minform.amphibole(hornblende, basis="23O")
    assert e13["Fe3"] != e23["Fe3"]
    assert e13["Mg#"] != e23["Mg#"]


def test_ferric_iron_is_reported_not_hidden():
    f = split_iron({"SiO2": 45.0, "Al2O3": 8.0, "FeO": 14.0, "MgO": 13.0,
                    "CaO": 11.0, "Na2O": 1.6}, 23.0)
    assert "charge balance" in f.note


def test_fluorine_occupies_an_anion_site():
    """Fluorine competes with oxygen for anion sites, so it lowers the cations per anion total.

    Apatite is the obvious case but a poor test: converting to oxides double-counts the oxygen that
    phosphate already carries, which makes the anion total ambiguous by half an atom. An amphibole
    does not have that problem, and fluoriferous amphibole is the ordinary analytical case anyway.
    """
    base = {"SiO2": 45.0, "TiO2": 1.2, "Al2O3": 8.0, "FeO": 14.0, "MnO": 0.3,
            "MgO": 13.0, "CaO": 11.0, "Na2O": 1.6, "K2O": 0.6}
    fluor = {**base, "F": 1.5}
    plain = normalise_oxygens(base, 24.0)
    with_f = normalise_oxygens(fluor, 24.0)
    assert with_f["F"] > 0.5
    # fluorine takes up anion sites, so there is less room for the cations that balance them
    assert with_f["Si"] < plain["Si"]
    assert abs(with_f.charge) < 1.0


def test_apatite_anion_basis_is_ambiguous_by_half_an_atom():
    """Documents a genuine convention problem rather than pretending it away."""
    apatite = {"CaO": 54.72, "P2O5": 41.56, "F": 3.71}
    on_13 = normalise_oxygens(apatite, 13.0)
    on_13_5 = normalise_oxygens(apatite, 13.5)
    assert on_13["Ca"] < on_13_5["Ca"]
    assert abs(on_13_5["Ca"] - 5.0) < 0.1


def test_basis_is_recorded():
    f, _ = minform.pyroxene(DIOPSIDE)
    assert "6" in f.basis and "O" in f.basis


def test_empty_input_raises():
    with pytest.raises(ValueError):
        minform.normalise_oxygens({}, 6.0)
