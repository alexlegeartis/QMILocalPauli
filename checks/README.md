# Numerical checks for Estimating Quantum Mutual Information with Local Pauli Measurements

Alexey Kravatskiy, assisted by Astra 6.3

Run the commands from the directory containing check.sh. The five programs verify finite inequalities and identities in the paper. The proofs of the statistical and asymptotic claims are in the article.

## Reproduction

The reference environment used Python 3.12.16, SymPy 1.14.0 and mpmath 1.3.0. A standard Python installation and the packages pinned in requirements.txt suffice. An isolated environment is optional. With the dependencies available, no network access or external solver is needed.

```sh
python3 -m pip install -r requirements.txt
sh check.sh > local-checks.txt
diff -u checks.txt local-checks.txt
```

Keep Python assertions enabled. A failed check exits with nonzero status. The first output line reports versions. Different Python and dependency versions may change this line or interval formatting. On the reference machine two runs took 15.0 and 12.3 seconds including startup.

| File | Role in the paper |
| --- | --- |
| checks/blocks.py | Appendix A. Exact block matrices and Pauli projectors on up to three sites, including all 27 settings and the lower bound 10.217762. |
| checks/lower.py | Appendices B and C. Entropy lower-bound rate, cutoff and code inequalities, finite checks of the ordered coloring identity. |
| checks/guide.py | Appendices D and F. Pauli phases and one-site polynomial, including 918 Bernstein coefficients per correction. |
| checks/pairs.py | Appendix D. Reduced matrices, diagonal majorant, endpoint norm bounds and interpolation. |
| checks/rates.py | Appendices D to F. Uniform margin on 1,200 cells, the estimation upper bound and the entropy approximation margins. |

The exact computations use integers and SymPy. The scripts lower.py, pairs.py and rates.py use mpmath.iv at 60, 55 and 50 decimal places, respectively. The program symbols follow the algebra of the individual certificates. In blocks.py the local variable g denotes the Gram coefficient written as ℓ₀ in the article. The scripts do not perform a parameter search.

