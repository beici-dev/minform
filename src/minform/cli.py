# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 beici-dev
"""Command line entry point.

    minform analyses.csv --mineral pyroxene
    minform analyses.csv --mineral amphibole --basis 13eCNK
    minform demo

A microprobe table is what a laboratory returns: one row per analysis, one column per oxide. This
reads that table directly and prints a formula table with the basis and the charge imbalance, which
are the two things needed to decide whether the numbers are worth using.
"""
import argparse
import csv
import pathlib

from . import amphibole, feldspar, garnet, olivine, pyroxene

MINERALS = {
    "feldspar": feldspar, "pyroxene": pyroxene, "olivine": olivine,
    "garnet": garnet, "amphibole": amphibole,
}
NAME_COLUMNS = ("sample", "name", "id", "analysis", "point", "Sample", "Name", "Point")

DEMO = {
    "diopside": ("pyroxene", {"SiO2": 55.49, "MgO": 18.61, "CaO": 25.90}),
    "albite": ("feldspar", {"SiO2": 68.74, "Al2O3": 19.44, "Na2O": 11.82}),
    "forsterite": ("olivine", {"SiO2": 42.71, "MgO": 57.29}),
    "almandine": ("garnet", {"SiO2": 36.15, "Al2O3": 20.48, "FeO": 43.37}),
    "hornblende": ("amphibole", {"SiO2": 49.746, "Al2O3": 12.060, "MgO": 14.301,
                                 "FeO": 8.497, "CaO": 13.265, "H2O": 2.131}),
}


def _numeric(text):
    try:
        float(text)
        return True
    except (TypeError, ValueError):
        return False


def read_table(path):
    p = pathlib.Path(path)
    with p.open(newline="", encoding="utf-8-sig") as fh:
        rows = list(csv.DictReader(fh))
    if not rows:
        raise SystemExit(f"{path} has no rows")
    label = next((c for c in rows[0] if c in NAME_COLUMNS), None)
    out = {}
    for i, row in enumerate(rows):
        key = row[label] if label else f"{p.stem}[{i + 1}]"
        out[key] = {k: float(v) for k, v in row.items()
                    if k and k != label and v not in (None, "") and _numeric(v)}
    return out


def run(analysis, mineral, basis=None):
    if mineral == "amphibole":
        return amphibole(analysis, basis=basis or "13eCNK")
    return MINERALS[mineral](analysis)


def main(argv=None):
    ap = argparse.ArgumentParser(prog="minform", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("file", nargs="?", help="CSV of microprobe analyses")
    ap.add_argument("--mineral", choices=sorted(MINERALS), default="pyroxene")
    ap.add_argument("--basis", choices=["13eCNK", "23O"], default="13eCNK",
                    help="amphibole normalisation basis")
    ap.add_argument("--demo", action="store_true")
    args = ap.parse_args(argv)

    if args.demo or not args.file:
        print(f"{'name':<12}{'basis':<34}{'charge':>8}")
        for name, (mineral, analysis) in DEMO.items():
            f, ends = run(analysis, mineral, args.basis)
            print(f"{name:<12}{f.basis[:33]:<34}{f.charge:>+8.3f}")
            print(f"  {'  '.join(f'{k} {v:.3f}' for k, v in ends.items())}")
        return 0

    table = read_table(args.file)
    print(f"{'sample':<16}{'cations':>9}{'charge':>9}   end members")
    for name, analysis in table.items():
        f, ends = run(analysis, args.mineral, args.basis)
        cations = sum(v for k, v in f.apfu.items() if k not in ("F", "Cl", "H"))
        ends_txt = "  ".join(f"{k} {v:.1f}" for k, v in ends.items())
        print(f"{name:<16}{cations:>9.3f}{f.charge:>+9.3f}   {ends_txt}")
    print(f"\nbasis: {next(iter(table.values())) and run(next(iter(table.values())), args.mineral, args.basis)[0].basis}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
