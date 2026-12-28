# Numerical verification

[Paper](https://github.com/alexlegeartis/QMILocalPauli/blob/main/paper/QMI-Local-Pauli.pdf) · [Reference output](checks.txt) · [Dependencies](requirements.txt)

The programs check finite inequalities and algebraic identities for the parameters in the paper. The proofs of the statistical and asymptotic claims are in the appendices.

## Guide to the checks

| Program | Location in the paper | Calculation |
| --- | --- | --- |
| [blocks.py](blocks.py) | Theorems 2–3, Sections A.7–A.9, (A.13) | One-, two- and three-site blocks, including all 27 three-site settings. Checks the sector variances, the squared Fisher norm and the lower bound 10.217762. |
| [lower.py](lower.py) | (B.1), Lemmas 6–8, Sections B.2–B.4 and C.1 | Lower base 85.7204417974…, cutoff, counting and code inequalities. Tests the ordered coloring identity on finite examples. |
| [guide.py](guide.py) | Lemma 12, (D.12), Sections D.4 and F.2 | Pauli product covariance and 918 rational Bernstein coefficients for each of the two eigenvalue patterns. |
| [pairs.py](pairs.py) | Lemma 13, Section D.5 | Two-index reduction, diagonal majorant, synthesis bounds on 1,000 intervals for each endpoint and interpolation. |
| [rates.py](rates.py) | Lemma 15, (D.17)–(D.18), Sections E.3, F.1 and F.3 | Three weight ranges, including 1,200 cells on [0.76, 1], entropy margins and the upper bound 94.63727 at 0.1 bit. |

## Reproduce the calculations

Run these commands in the directory containing this README, either in the repository or in the ancillary files. The first command installs the pinned dependencies. The second prints one PASS line per program with references to the paper.

~~~sh
python3 -m pip install -r requirements.txt
sh check.sh
~~~

For all intermediate values and a comparison with the reference run, use

~~~sh
sh check.sh --verbose > local-checks.txt
diff -u checks.txt local-checks.txt
~~~

The reference environment used Python 3.12.16, SymPy 1.14.0 and mpmath 1.3.0. Different versions may affect the header or number formatting. Each failed assertion stops the script. Once the dependencies are installed, the checks need no external solver, data files or network access.

## Arithmetic

The exact calculations use Python integers and SymPy. The interval calculations use `mpmath.iv` at 60 decimal places in `lower.py`, 55 in `pairs.py` and 50 in `rates.py`. Input decimals are parsed from strings or represented as rational numbers. The programs check the chosen parameters without running an optimization search.

The variable `g` in `blocks.py` denotes the Gram coefficient written as ℓ₀ in Appendix A. The variable `n` in `pairs.py` bounds the quantity $q_0=1-d^2$ in Lemma 13 at the left endpoint of each interval.
