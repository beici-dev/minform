# minform

Mineral formula recalculation from electron microprobe analyses.

[![site](https://img.shields.io/badge/all%20five%20tools-one%20page-0a6b7c)](https://beici-dev.github.io/beici-dev/)
[![ci](https://github.com/beici-dev/minform/actions/workflows/ci.yml/badge.svg)](https://github.com/beici-dev/minform/actions/workflows/ci.yml)
[![Open in Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/beici-dev/minform/blob/main/mineral-formula-in-thirty-seconds.ipynb)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25011912.svg)](https://doi.org/10.5281/zenodo.25011912)

![Figure 1. Same hornblende analysis on two normalisation bases.](docs/overview.png)

*Figure 1. The same imperfect hornblende analysis recalculated on the 23O and 13eCNK bases. Fe³⁺, Mg# and tetrahedral Al change substantially; the basis, residual charge and formula travel together in the result.*

## Why

An electron microprobe returns oxide weight percentages, and every petrologist turns those into a
mineral formula in a spreadsheet. The spreadsheets disagree with each other, because decisions are
buried inside the arithmetic and each one changes the answer:

1. **The normalisation basis.** Per formula unit on a fixed number of anions, or on a fixed number
   of cations. For amphiboles this is not cosmetic.
2. **How ferric iron is estimated.** The probe measures total iron. Splitting it needs a
   constraint, and many published tables do not say which one they used.
3. **The anion total.** A complete amphibole has 24 anions when the hydroxyl is counted. Analyses
   that do not report water are conventionally put on 23. Applying the wrong one to the other
   produces a formula that is not an amphibole, and it does so quietly.

This library makes all three explicit. Every result carries the basis it used and the residual
electrostatic imbalance, which is the number that tells you whether to believe the formula.

## The mistake this library exists because of

The obvious way to estimate ferric iron is to adjust it until the formula balances in charge. That
cannot work, and the reason is worth stating plainly:

> On a fixed oxygen basis, rebuilding the oxides from a constant total iron gives a composition that
> is charge neutral **for every ferric fraction**, because FeO and Fe2O3 are each internally
> balanced. The charge is zero everywhere. The search has nothing to follow, so the answer is
> decided by floating-point noise.

This was the first implementation here. It gave a plausible-looking ferric estimate, and a test that
compared two normalisation bases passed on Python 3.11 and failed on 3.12 — because the two answers
were both being pulled from numerical dust.

The fix is Droop's method (1987), which uses a constraint that is not degenerate. Ferrous iron
supplies one cation per oxygen; ferric iron supplies two cations per three oxygens. So on a fixed
anion basis the cation total falls monotonically as the ferric fraction rises, and setting it to the
stoichiometric value gives a unique answer:

    def test_stoichiometric_amphibole_needs_no_ferric_iron():
        _, e23 = minform.amphibole(STOICH_AMPHIBOLE, basis="23O")
        assert e23["Fe3"] == pytest.approx(0.0, abs=0.01)

## The point, in one example

A real analysis is never exactly ideal. On an imperfect hornblende the two conventions part company:

| basis | ferric iron | Mg number | tetrahedral Al | cations |
| --- | ---: | ---: | ---: | ---: |
| 24 anions, cation total 15 | 1.717 | 98.7 | 1.40 | 15.00 |
| 13 cations excluding Ca, Na, K | 0.701 | 72.7 | 1.25 | 15.35 |

Both appear in published work. They differ by a factor of about 2.5 in ferric iron and by 26
points of magnesium number. The second is what the International Mineralogical Association
recommends, because normalising to a cation count does not force ferric iron to absorb analytical
error.

> **Correction note:** an earlier release returned 0.878 / 76.0 on the 13eCNK row because the
> oxygen-balance bisection in `ferric_from_oxygen()` searched in the wrong direction and stopped at
> x = 0.5. The fixed routine hits the true root (x = 0.398912, 23.000 oxygens, Fe3 = 0.700533,
> Mg# = 72.6609); the 23O row is unchanged. Regression test:
> `test_13ecnk_ferric_iron_satisfies_oxygen_balance`. See
> [issue #1](https://github.com/beici-dev/minform/issues/1) and
> [PR #2](https://github.com/beici-dev/minform/pull/2).

    >>> import minform
    >>> for basis in ("23O", "13eCNK"):
    ...     formula, ends = minform.amphibole(hornblende, basis=basis)
    ...     print(basis, round(ends["Fe3"], 3), round(ends["Mg#"], 1))

On a stoichiometric, all-ferrous amphibole both bases return zero ferric iron and 15 cations, which
is the check that the arithmetic is right before the conventions start to matter.

## Three ways to use it

| | what you need | what you get |
| --- | --- | --- |
| **Read it here on GitHub** | nothing | the code and the outputs it produced |
| **Run it on Colab** | a Google account | an editable copy that runs in the browser |
| **Run it locally** | Python 3.10 or later | the same, on your own machine |

The notebook committed here has its outputs saved, so the GitHub view shows what the code produces
without running anything. The Colab link is a convenience rather than an archive: it depends on an
undocumented Google URL scheme and now asks for a sign-in. The durable copies are this repository and
the DOI-archived release, both of which will outlast any of the three routes above.

To run it locally:

    pip install -e ".[test]"
    jupyter lab mineral-formula-in-thirty-seconds.ipynb

### Try it without installing anything

Open the notebook in Colab, paste one microprobe row, and read the formula. It needs no
installation beyond one pip cell.

## What it does

- **Normalisation** on an anion basis or a cation basis, with fluorine and chlorine counted as
  anions and hydrogen excluded from the structural cation total
- **Ferric iron** by Droop cation balance, with the residual imbalance reported rather than forced
  to zero
- **Feldspar** as Or / Ab / An on 8 oxygens
- **Pyroxene** as Wo / En / Fs on 6 oxygens, 4 cations
- **Olivine** as Fo / Fa on 4 oxygens
- **Garnet** as Alm / Prp / Sps / Grs / And on 12 oxygens, 8 cations
- **Amphibole** on both conventions, choosing 23 or 24 anions from whether the analysis reports
  water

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
amphibole   Fe3 0.000, 15.00 cations, 24.00 anions
```

That test is independent of any published table and catches every error in the normalisation
arithmetic, which is where the errors actually are.

## What this does not do

It does not identify minerals, it does not decide which site a cation occupies when that is
genuinely ambiguous, and it does not implement the full IMA nomenclature schemes for amphibole or
pyroxene species names. It gets you to a formula and a set of end members, and tells you how well
the formula balances.

Apatite is a known gap: converting to oxides double-counts the oxygen that phosphate already
carries, so the anion total is ambiguous by half an atom. There is a test that documents this rather
than a function that pretends to solve it.

## Install

    pip install -e ".[test]"
    pytest tests -q

## References

- Droop (1987). A general equation for estimating Fe3+ concentrations in ferromagnesian silicates
  and oxides from microprobe analyses, using stoichiometric criteria. Mineralogical Magazine 51,
  431-435.
- Leake et al. (1997). Nomenclature of amphiboles. Report of the Subcommittee on Amphiboles of the
  International Mineralogical Association. American Mineralogist 82, 1019-1037.
- Deer, Howie & Zussman. An Introduction to the Rock-Forming Minerals.

## Related

- [petrocalc](https://github.com/beici-dev/petrocalc) - whole-rock norms from oxides, where this
  library does single minerals from the same kind of analysis
- [sedchem](https://github.com/beici-dev/sedchem) - harmonised marine sediment geochemistry
- [grainstat](https://github.com/beici-dev/grainstat) - grain size statistics
- [bc-prospectivity](https://github.com/beici-dev/bc-prospectivity) - how spatial cross-validation
  inflates reported skill

All of them are by the same author and share one idea: a number is only worth reporting if someone
can check it.
