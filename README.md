# Proof of Conjecture 10.1 (`arXiv:2611.38934v1`)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24825605.svg)](https://doi.org/10.5281/zenodo.24825605)

This repository contains a complete, elementary proof and independent Python/SymPy verification resolving **Conjecture 10.1** of A. M. Alanazi, G. Kalita, P. J. Mahanta, and M. P. Saikia, *Inequalities and Parity Biases involving Partitions with Parts Separated by Parity* ([arXiv:2611.38934v1](https://arxiv.org/html/2611.38934v1), November 28, 2026).

- **Zenodo Concept DOI (all versions):** [10.5281/zenodo.24825605](https://doi.org/10.5281/zenodo.24825605)
- **Version `v1.0.0` DOI:** [10.5281/zenodo.24825606](https://doi.org/10.5281/zenodo.24825606)

## Main Result

In the Ballantine–Welch convention `(BW)` for non-unitary partitions (forbidding parts equal to `1`), for every integer $k \ge 1$:

$$q_{ed}^{ou}(2k) \le p(k) \le q_{od}^{eu}(2k),$$

where $p(k)$ is the unrestricted partition function, with strict inequality $q_{ed}^{ou}(2k) < p(k)$ for $k = 2$ and every $k \ge 4$, and equality $q_{ed}^{ou}(2k) = p(k) = q_{od}^{eu}(2k)$ precisely for $k \in \{1, 3\}$. In particular,

$$q_{ed}^{ou}(n) < q_{od}^{eu}(n) \quad \text{for all even } n > 6.$$

## Repository Contents

- `proof_conjecture_10_1.tex` — Self-contained LaTeX manuscript (compiled PDF attached to the `v1.0.0` GitHub release).
- `verify_conjecture_10_1.py` — Independent brute-force, $q$-series, and symbolic SymPy verification script.
- `.zenodo.json` — Zenodo archive metadata.
- `CITATION.cff` — Standard citation metadata.
- `.github/workflows/verify.yml` — Continuous integration workflow verifying all lemmas and identities.

## Running Verification Locally

```bash
pip install sympy
python3 verify_conjecture_10_1.py
```

## Author

Gaurang Kumar (`gaurangk.inbox@gmail.com`, GitHub: `@hapybeing`)
