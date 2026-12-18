# Four reversals in minimax-regret demand for a binary prediction experiment

Verification software v1.0.0 for [Atsuo Sadahiro, Hexagon 2612.03718v1](https://hexagonmath.org/2612.03718v1).

## Reproduce the finite certificate

Extract the archive and run `python3 test.py` in this directory with Python 3.10 or later. No network access, manuscript or third-party packages are needed. Tested with CPython 3.12.16. The test runs the exact rational computation, compares all 38 rows with bounds.csv (allowing platform line endings), then checks the displayed numbers against both ends of the enclosures.

To inspect the output, run `python3 verify.py > check.csv` with assertions enabled. Each integer bound in bounds.csv is scaled by 10^16. Divide by that factor to obtain the corresponding endpoint. G is the purchase threshold, L is the maximum gross gain and t is the contact point. The cutoff is the winning threshold or "end" for t=1. The local expansion fields alpha, beta and width are blank for endpoint cases.

The only strict decreases of G for consecutive sizes in the checked range occur at 11→12, 13→14, 15→16 and 17→18. At price 0.46 the threshold comparison alternates over 10–13 pairs. The four decreases are across prices. They do not imply four switches at one price.

## Tables and figure

- `python3 check_tables.py` checks the numeric rows in table_values.txt extracted from the submission source. With the original source available, run `python3 check_tables.py /path/to/main.tex` to check that file directly. The parser expects the v1 LaTeX layout. It checks 8 endpoints, 15 cutoffs and 90 rounded entries.
- Optionally run `python3 figure.py` with Matplotlib (tested with 3.10.8) to draw thresholds.pdf from lower bounds for h=10 through 20. PDF bytes depend on the plotting environment.

Generative AI developed the analysis and code. These finite checks rely on the analytic arguments in the paper, including the extension to all larger sizes. They do not formally verify those arguments. The MIT license covers this software package. The paper is distributed separately.
