# ChemFormula

![Python](https://img.shields.io/badge/Python-3.10%2B-3776AB) ![Dependencies](https://img.shields.io/badge/dependencies-none-16A34A) ![License](https://img.shields.io/badge/license-MIT-blue)

<p align="center"><img src="assets/banner.svg" alt="ChemFormula animated banner" width="100%"></p>

ChemFormula turns a formula such as Ca(OH)2 or CuSO4·5H2O into an atom count, molar mass and mass-percentage report. It is an offline educational calculator, not a lab procedure guide.

## Features
- Parses nested parentheses and numeric subscripts.
- Supports hydrate segments separated by a middle dot or period.
- Calculates molar mass from a bundled atomic-weight table.
- Reports atom counts and elemental mass percentages.

## Quick start
Python 3.10+; Python standard library only.

```bash
python3 main.py 'Ca(OH)2'
python3 main.py 'CuSO4·5H2O' --json
python3 main.py --self-test
python3 -m unittest discover -s tests -v
```

## Input and output
Provide a chemical formula as a command-line argument. The output includes atom counts, molar mass in g/mol and elemental mass percentages.

## Scope
The parser supports neutral formulas and a curated element table. It intentionally rejects charge notation, isotope notation and unsupported elements instead of guessing.

## Layout
- `main.py` - command-line application.
- `tests/test_main.py` - synthetic regression tests.
- `assets/banner.svg` - lightweight animated project graphic.
- `.github/workflows/tests.yml` - automated test workflow.

## Contributing
Include a small synthetic fixture and an expected result with bug reports. Keep processing local and add regression tests for new behavior.

## License
MIT. See [LICENSE](LICENSE).

More projects and notes: [error404dt.ir](https://error404dt.ir).
