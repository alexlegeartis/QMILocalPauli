# Estimating Quantum Mutual Information with Local Pauli Measurements

Alexey Kravatskiy  
*assisted by Astra 6.3*

[Read the paper](QMI-Local-Pauli.pdf) · [Standalone TeX](QMI-Local-Pauli.tex) · [Bibliography](refs.bib) · [Numerical checks](checks/README.md)

The paper studies the number of copies needed to test independence, estimate quantum mutual information and reconstruct a state of two registers of $n$ qubits each. Each copy is measured in local Pauli bases. The settings may depend on all previous records.

Figure 1 compares the exponential bases per register. Table 1 specifies the parameter ranges, including tests with positive tolerance. Figure 2 links the main arguments to their proofs in Appendices A–F. The bounds concern copy complexity with unrestricted classical computation. The exact exponents for general independence testing and QMI estimation remain open.

## Build the paper

The modular source starts in [article.tex](article.tex). The main text is in [main.tex](main.tex). The appendices, in order, are [testing.tex](testing.tex), [priors.tex](priors.tex), [adaptive.tex](adaptive.tex), [moments.tex](moments.tex), [estimator.tex](estimator.tex) and [certificates.tex](certificates.tex).

With pdfLaTeX, BibTeX, the packages listed in `article.tex` and Python 3 installed, run from the repository root

```sh
sh build.sh
python3 -B flatten.py
```

The first command builds `QMI-Local-Pauli.pdf`. The second overwrites `QMI-Local-Pauli.tex` with the source and bibliography in one file. To use this export in isolation, run pdfLaTeX three times in a fresh directory. Both figures use TikZ and require no external graphics.

## Reproduce the numerical bounds

The scripts use rational and interval arithmetic for the finite inequalities in the proofs. See [checks/README.md](checks/README.md) for the scope of each program, arithmetic precision and reference timings. Keep Python assertions enabled.

```sh
python3 -m pip install -r requirements.txt
sh check.sh > local-checks.txt
diff -u checks.txt local-checks.txt
```

The reference output was obtained with Python 3.12.16, SymPy 1.14.0 and mpmath 1.3.0. Other versions can affect the first line and number formatting. The scripts need no external data or solver.
