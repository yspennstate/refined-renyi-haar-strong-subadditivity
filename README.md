# The first strong subadditivity violation for refined Rényi entropy in Haar random states

Yitzchak Shmalo · 29 December 2026

[Read the paper](refined-renyi.pdf) · [TeX source](refined-renyi.tex) · [Rational enclosure](certificate.json)

For a Haar random pure state on four systems, the strong subadditivity defect of refined Rényi entropy can stay negative in the large-dimension limit only above a critical order. For every integer ℓ ≥ 2, when both outer dimensions are at least ℓ that order is P(ℓ), where the balanced dimensions (ℓ, m, ℓ, m) change sign. P(ℓ) grows like e π^(-1/3) ℓ^(2/3). Over all dimensions the threshold is P(2), which lies between 4.188812110056125841991849652147 and 4.188812110056125841991849652148. For Haar vectors chosen in every dimension, almost surely the defects are positive below P(ℓ) once the total dimension is large, and the first order at which one of them vanishes tends to P(ℓ). The probability of a violation at the threshold itself is open.

## Version 2

Theorems 1.2 and 1.3 now cover every lower bound ℓ on the outer dimensions, which was an open problem in version 1. The interval estimates and their polynomial certificate are replaced by a short argument from the differential equation of the profile. Theorem 10.1 on the sign for individual states is new. Version 1 is commit 8eea32b.

## Reproducing the checks

Run the commands below from this directory with Python 3.10 or later.

| Command | Result |
| --- | --- |
| `python -I -B certify.py` | [Thirty-place threshold bound and five defects](certificate.json) |
| `python -I -B check_floors.py` | [The inequality for several lower bounds](check-floors-output.txt) |
| `python -I -B check_sign.py` | [Spectral estimates used for individual states](sign-checks.json) |
| `python -B check.py` | [Quadrature and shape checks](check-output.json) |

`certify.py` and `check_floors.py` use the standard library. The bracket is established with rational arithmetic in `certify.py`; the other scripts are numerical tests and are not used in any proof. `check_sign.py` needs NumPy and `check.py` needs mpmath 1.3.0. An optional diagnostic, `python -B check_ratio.py`, also uses NumPy and SciPy and writes [check_ratio.json](check_ratio.json). The Wolfram Language file contains additional expressions. The scripts should be run with assertions enabled.

Compile with pdfLaTeX three times using `pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error refined-renyi.tex`. The build used SOURCE_DATE_EPOCH=1798541129 and FORCE_SOURCE_DATE=1. Font and TeX versions affect binary reproducibility. The paper includes affiliations, sources, funding, competing interests and the role of AI. The internal technical checks are not journal peer review.
