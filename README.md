# The first strong subadditivity violation for refined Rényi entropy in Haar random states

Yitzchak Shmalo · 29 December 2026

[Read the paper](refined-renyi.pdf) · [TeX source](refined-renyi.tex) · [Rational enclosure](certificate.json) · [Exact profile verification](exact-verification.txt)

The first persistent negative strong-subadditivity defect for complex Haar pure states occurs above the unique critical order between 4.188812110056125841991849652147 and 4.188812110056125841991849652148. Integer dimensions matter. The associated continuous profile stops being concave at 2 + √3. The proof controls unequal dimension increments. In the balanced family it also gives a strictly increasing threshold curve, its three-term expansion, and almost sure convergence of the first violating order across all integer outer dimensions. The probability at equality is outside this version's claims.

## Reproducing the checks

Run the commands below from this directory with Python 3.10 or later. The rational checks and tests use the standard library. The files named on the right are the saved results.

| Command | Result |
| --- | --- |
| `python -I -B exact_ratio.py` | [Eight polynomial signs and two endpoint signs](exact-verification.txt) |
| `python -I -B test_exact.py` | [Regression tests](test-verification.txt) |
| `python -I -B certify.py` | [Thirty-place threshold bound and five defects](certificate.json) |
| `python -B check.py` | [Independent quadrature and shape checks](check-output.json) |

The numerical cross-check uses mpmath 1.3.0. An optional diagnostic, `python -B check_ratio.py`, also uses NumPy and SciPy. It writes [check_ratio.json](check_ratio.json). The Wolfram Language file contains additional expressions. No Wolfram run is needed for the proofs. The two endpoint signs are established with rational arithmetic. The scripts should be run with assertions enabled.

Compile with pdfLaTeX three times using `pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error refined-renyi.tex`. The build used SOURCE_DATE_EPOCH=1798541129 and FORCE_SOURCE_DATE=1. Font and TeX versions affect binary reproducibility. The paper includes affiliations, sources, funding, competing interests and the role of AI. The internal technical checks are not journal peer review.
