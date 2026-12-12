# AGENTS.md

Instructions for anyone working in this repository, human or model.

## What this is

Mineral formula recalculation with the Droop (1987) ferric iron estimate.

## Run it

```
python -m pytest tests -q
python -m minform.cli --help
```

**Verify before you claim a change works:** All tests pass; the Droop path is covered by the suite.

## Rules

- Charge balance on a fixed oxygen basis is degenerate: FeO and Fe2O3 are each internally neutral, so nothing moves. Use the cation-total constraint instead.
- Amphibole anion basis is 24 with H2O or halogen reported, 23 when dry.

## Do not

- Do not present a charge-balanced Fe3+ split as a result; it is arithmetic on an assumption.

## Licence

Apache-2.0 — copyright beici-dev.
