# minform

Mineral formula recalculation from electron microprobe analyses.

[![ci](https://github.com/beici-dev/minform/actions/workflows/ci.yml/badge.svg)](https://github.com/beici-dev/minform/actions/workflows/ci.yml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25011912.svg)](https://doi.org/10.5281/zenodo.25011912)

## Why

An electron microprobe returns oxide weight percentages, and every petrologist turns those into a
mineral formula in a spreadsheet. The spreadsheets disagree with each other, because three decisions
are buried inside the arithmetic and each one changes the answer:

1. **The normalisation basis.** Per formula unit on a fixed number of oxygens, or on a fixed number
   of cations. For amphiboles this is not cosmetic.
2. **How ferric iron is estimated.** The probe measures total iron. Splitting it needs an
   assumption, and many published tables do not state theirs.
3. **Site assignment.** Which cation goes where, when the sites cannot be observed directly.

This library makes all three explicit. Every result carries the basis it used and the electrostatic
imbalance that tells you whether to believe it.

## The point, in one example

The same hornblende analysis, recalculated on the two bases that appear in the literature:

| basis | ferric iron | Mg number | tetrahedral Al |
| --- | ---: | ---: | ---: |
| 23 oxygens | 1.509 | 91.9 | 1.37 |
| 13 cations excluding Ca, Na, K | 1.639 | 94.9 | 0.00 |

Both are reported in published work. They are not the same number, and the second is what the
International Mineralogical Association recommends, because it does not force ferric iron to absorb
analytical error.

    >>> import minform
    >>> h = {"SiO2": 45.0, "TiO2": 1.2, "Al2O3": 8.0, "FeO": 14.0, "MnO": 0.3,
    ...      "MgO": 13.0, "CaO": 11.0, "Na2O": 1.6, "K2O": 0.6}
    >>> for basis in ("23O", "13eCNK"):
    ...     formula, ends = minform.amphibole(h, basis=basis)
    ...     print(basis, round(ends["Fe3"], 3), round(ends["Mg#"], 1))

## What it does

- **Normalisation** on an oxygen basis or a cation basis, with fluorine and chlorine counted as
  anions
- **Ferric iron** by charge balance, on either basis, reporting the residual imbalance rather than
  hiding it
- **Feldspar** as Or / Ab / An on 8 oxygens
- **Pyroxene** as Wo / En / Fs on 6 oxygens
- **Olivine** as Fo / Fa on 4 oxygens
- **Garnet** as Alm / Prp / Sps / Grs / And on 12 oxygens
- **Amphibole** on both the 23-oxygen and 13eCNK bases, with Mg number, tetrahedral aluminium and
  A-site occupancy

## Validation

Each mineral is tested by round trip: start from an ideal composition, convert to the oxide weight
percentages a probe would report, recalculate, and check the original is recovered.

```
diopside    Wo 50.0  En 50.0  Fs 0.0
albite      Ab 100.0
anorthite   An 100.0
forsterite  Fo 100.0
fayalite    Fa 100.0
almandine   Alm 100.0
pyrope      Prp 100.0
```

That test is independent of any published table and catches every error in the normalisation
arithmetic, which is where the errors actually are.

## Cite it

The concept DOI always resolves to the most recent version:

    beici-dev (2026). minform: mineral formula recalculation with the basis made explicit.
    Zenodo. https://doi.org/10.5281/zenodo.25011912

This release specifically: https://doi.org/10.5281/zenodo.25011913

## What this does not do

It does not identify minerals, it does not decide which sites a cation occupies when that is
genuinely ambiguous, and it does not implement the full IMA nomenclature schemes for amphibole or
pyroxene species names. It gets you to a formula and a set of end members, and tells you how well
the formula balances.

Apatite is a known gap: converting to oxides double-counts the oxygen that phosphate already
carries, so the anion total is ambiguous by half an atom. There is a test that documents this rather
than a function that pretends to solve it.

## Install

    pip install -e ".[test]"
    pytest tests -q

## Related

- [petrocalc](https://github.com/beici-dev/petrocalc) - whole-rock norms from oxides, where this
  library does single minerals from the same kind of analysis
- [sedchem](https://github.com/beici-dev/sedchem) - harmonised marine sediment geochemistry
- [grainstat](https://github.com/beici-dev/grainstat) - grain size statistics
- [bc-prospectivity](https://github.com/beici-dev/bc-prospectivity) - how spatial cross-validation
  inflates reported skill

All of them are by the same author and share one idea: a number is only worth reporting if someone
can check it.

## References

- Leake et al. (1997). Nomenclature of amphiboles. Report of the Subcommittee on Amphiboles of the
  International Mineralogical Association. American Mineralogist 82, 1019-1037.
- Deer, Howie & Zussman. An Introduction to the Rock-Forming Minerals.
- Droop (1987). A general equation for estimating Fe3+ concentrations in ferromagnesian silicates
  and oxides from microprobe analyses, using stoichiometric criteria. Mineralogical Magazine 51,
  431-435.
