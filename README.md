# Multidimensional Quantum Cryptanalysis of Discrete Logarithms on Kummer Varieties of Genus $g \in \{1, 2\}$

Verification suite and numerical artifact accompanying the paper:  
**Alexander A. Osipov**, *"Multidimensional Quantum Cryptanalysis of Discrete Logarithms on Kummer Varieties of Genus $g \in \{1, 2\}$: Sign-Branch Aggregation and Depth–Qubit Pareto Frontier"* (2026).

## Overview

The standalone script `verify_kummer_dlog.py` (standard Python 3 library only, zero external dependencies) validates all four analytical and numerical components of the paper:

1. **Level 1 — Algebraic Kummer Oracle ($\mathcal{K}_{1009}$):**
   - Verifies Gaudry's division-free theta doubling and differential addition in $\mathbb{P}^3(\mathbb{F}_{1009})$ on a nontrivial Kummer surface with theta constants $(1:2:3:5)$ and base point $P = (1:8:54:7)$ ($[2]P = (1:789:516:952)$).
   - Confirms **50/50** exact agreement between the $w=2$ windowed differential ladder with precomputed QROM nodes and scalar reference multiples.
   - Verifies the branch sign isomorphism $\pi(\varphi_\epsilon(\mathbf{x})) = \pi(\varphi_{\mathbf{1}}(J_\epsilon \mathbf{x})) = \pi(\varphi_{\mathbf{1}}(-J_\epsilon \mathbf{x}))$ across all $2^{s-1} = 8$ branches of the Lubicz–Robert tree ($s=4$).
2. **Level 2 — End-to-End Key Recovery ($b = 32$ bits):**
   - Simulates $k_{\mathrm{runs}} = 10$ quantum runs with random branch signs $\epsilon \in \{+1\} \times \{\pm 1\}^3$, exact Dirichlet kernel rounding shifts $K_R(\boldsymbol{\delta})$, classical sign inversion $\tilde{\mathbf{y}} = J_\epsilon \mathbf{y}$, and LLL lattice reduction, recovering the secret key $k = 511\,616\,027$ ($\|\mathbf{v}_0\|_2 = 16.28$).
3. **Level 3 — Monte Carlo Post-Processing Validation ($b = 48$ bits):**
   - Runs $40$ independent campaigns ($520$ total executions) sampled from the conditional distribution of Theorem 1, achieving **40/40 (100.0%)** empirical success against the conservative binomial bound $\mathbb{P}(\mathrm{Bin}(13, 0.95) \ge 11) = 97.5\%$.
4. **Level 4 — Closed-Form Resource Bounds (Theorem 2, Corollary 1, Tables 1 & 2):**
   - Reproduces all qubit counts ($Q_{\mathcal{K}}$), Toffoli depths ($D_{\mathrm{run}}$), coherence windows ($T_{\mathrm{run}}$), total Toffoli gates ($\mathrm{Toff}_{\mathrm{tot}}$), and spacetime volumes for both genus $g=1$ (`secp256k1`) and genus $g=2$ ($\mathcal{K}_p$).

## Quick Start

```bash
python verify_kummer_dlog.py
```

Total runtime is ~48 seconds on a single CPU thread (Levels 1, 2, and 4 complete in < 0.3 s; Level 3 executes 40 full LLL reductions in pure Python).

## License

This code is released under the MIT License.

## Citation

If you use this artifact, please cite the accompanying preprint (IACR Cryptology ePrint Archive) and the Zenodo archive DOI.
