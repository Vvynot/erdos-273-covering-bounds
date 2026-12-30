# Explicit Half-Problem Covering System and Unbounded-Smoothness Impossibility Theorems for Erdős Problem #273

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25777486.svg)](https://doi.org/10.5281/zenodo.25777486)

Erdős Problem #273 (`https://www.erdosproblems.com/273`; Erdős–Graham 1980, p. 24) asks whether there exists a finite covering system of $\mathbb{Z}$ whose distinct moduli are all of the form $p - 1$ for primes $p \ge 5$. The full problem remains **open**.

This repository archives **five deterministically verified theorems** advancing both the constructive and impossibility sides (with strict IEEE-754 `FE_UPWARD` directed-rounding interval verification — no Lean 4 formalization yet):

1. **Theorem 1 (Constructive — Explicit 360-Modulus Cover for $S' \setminus \{2\}$):** An explicit covering system of $\mathbb{Z}$ using 360 strictly distinct moduli $m_i \ge 3$ such that $2m_i + 1$ is prime for every $i$ ($\max m_i = 7{,}736{,}040$, $\max p_i = 15{,}472{,}081$, $29$-smooth LCM, $\sum 1/m_i = 2.152647$). Equivalently, distinct moduli $p - 1$ ($p \ge 7$) cover 100% of odd integers $2\mathbb{Z} + 1$, and adjoining $0 \pmod 2$ ($p = 3$) gives a 361-modulus covering of $\mathbb{Z}$ avoiding $p = 5$ (modulus $4$).
2. **Theorem 2 (Unbounded-Smoothness Impossibility — $(p-1)/2$ Squarefree):** No finite covering system of $\mathbb{Z}$ exists with distinct moduli $p - 1$ ($p \ge 5$) and $(p-1)/2$ squarefree (certified upper bound **`0.976105 < 1`** integrated all the way to $\infty$, zero sieve theory).
3. **Theorem 3 (Unbounded-Smoothness Impossibility — $3 \nmid (p - 1)$):** Every covering system for Erdős #273 must contain at least one prime $p \equiv 1 \pmod 3$ (certified UB **`0.983553 < 1`** to $\infty$).
4. **Theorem 4 (Unbounded-Smoothness Impossibility — $4 \nmid (p - 1)$):** Every covering system for Erdős #273 must contain at least one prime $p \equiv 1 \pmod 4$ (certified UB **`0.766479 < 1`** to $\infty$). *(Also certified $8 \nmid (p-1) \land 3 \nmid (p-1)$: UB `0.430760 < 1`.)*
5. **Theorem 5 ($5$-Smooth Impossibility):** $\sum_{p \ge 5, P^+(p-1) \le 5} \frac{1}{p-1} \le 0.938463 < 1$.

## Key Documents
- [`RESULTS.md`](RESULTS.md), [`PRIOR_ART.md`](PRIOR_ART.md), [`VERIFICATION.md`](VERIFICATION.md), [`REPRODUCIBILITY.md`](REPRODUCIBILITY.md), [`CHANGELOG.md`](CHANGELOG.md), [`AUTHORS.md`](AUTHORS.md), [`SHA256SUMS`](SHA256SUMS).

## Quick Verification (~6s)
```bash
cd scripts
g++ -O2 -frounding-math -Wall -Wextra -std=c++17 verify_cert.cpp -o verify_cert
python3 verify.py
```
