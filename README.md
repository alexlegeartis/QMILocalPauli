# Estimating Quantum Mutual Information with Local Pauli Measurements

Alexey Kravatskiy  
*assisted by Astra 6.3*

[Read the paper](paper/QMI-Local-Pauli.pdf) · [Standalone TeX](paper/QMI-Local-Pauli.tex) · [LaTeX sources](paper/src) · [Numerical checks](verification/README.md)

How many copies of a bipartite quantum state are needed to test independence, estimate mutual information or reconstruct the full state? The paper compares all three tasks on two registers of $n$ qubits each. Each copy is measured in single-qubit Pauli bases chosen using previous records.

Figure 1 and Table 2 summarize the exponential bounds and their parameter ranges. Figure 2 shows how the proofs fit together. The bounds concern the number of copies with unrestricted classical computation.

## Reproduce the numerical bounds

With Python 3, SymPy and mpmath installed, run the following command from the repository root.

~~~sh
sh verification/check.sh
~~~

Each successful calculation prints a PASS line with the corresponding equation or lemma numbers. The first failure stops the run. For pinned versions and detailed output, see the [instructions](verification/README.md).

## Repository

| Directory | Contents | Run from the repository root |
| --- | --- | --- |
| [paper/](paper/) | PDF, standalone TeX, modular sources, bibliography and build instructions | `sh paper/build.sh` |
| [verification/](verification/) | Five numerical checks, pinned dependencies and reference output | `sh verification/check.sh` |

The two commands run independently. The [build instructions](paper/README.md) list the TeX requirements. The [verification guide](verification/README.md) maps the programs to the corresponding lemmas and equations.
