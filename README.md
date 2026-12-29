# Neural Codes

Code and data for *Counterexamples to Jeffs' Conjecture on Convex Neural Codes*. See [CITATION.cff](CITATION.cff).
It checks 58 minimal non-convex codes with nerve L28.

## Tests

Use Python 3.11 or newer. From the repository root, install pytest and run the tests.

```sh
python -m pip install pytest
python -m pytest
```

## Computations

Run the scripts in order from the repository root. They write JSON files in `results/`.

```sh
python scripts/enumerate_apex_links.py
python scripts/classify_l28_codes.py
python scripts/check_nonconvexity_certificates.py
python scripts/check_wheel_census.py
python scripts/check_convex_realizations.py
python scripts/check_split_cover_family.py
python scripts/check_absorption_census.py
```

Before running the last script, put the four published `{Four,Five,Six,Seven}Fac_WIRE_WHEEL_6.sage` files in `data/wheelscode/`. They are not included.
