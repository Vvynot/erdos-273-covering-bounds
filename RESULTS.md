# Mathematical Results Statement

## Problem
Erdős Problem #273 (`https://www.erdosproblems.com/273`): Does there exist a finite covering system of $\mathbb{Z}$ with strictly distinct moduli all of the form $p - 1$ for primes $p \ge 5$? Status: **Open in general**.

## Previous State of Knowledge
- Selfridge constructed a cover from divisors of $360$ when $p = 3$ (modulus $2$) is allowed.
- Recent 2026 finite-cutoff lower bounds on any hypothetical cover: `ideal_ombrer` ($p_{\max} > 877$, Jul 2026), Zeraoulia (`doi:10.5281/zenodo.21613011`, $\mathrm{lcm} \ge 393{,}120$, Jul 2026), `veljjanoski` (`github.com/veljjanoski/erdos273`, $\mathrm{lcm} \ge 8 \times 10^6$, Sep 2026 — also explicitly posed the half-problem $S' \setminus \{2\}$ and searched to $\mathrm{lcm} \le 15{,}120$ finding none), and Majchrzak (`doi:10.5281/zenodo.25027823`, $p_{\max} > 56{,}000$, Dec 2026).

## Exact Theorems
1. **Theorem 1 (Explicit 360-Modulus Cover for $S' \setminus \{2\}$):** Stored in `scripts/COMPLETE_SPRIME_NO2.txt` and `scripts/COMPLETE_SPRIME_NO2_PROOF.json` (161 base $11$-smooth moduli covering $\mathbb{Z} \setminus (0 \bmod 120)$ + 5-step fresh-prime cascade on $q \in \{13, 17, 23, 19, 29\}$ eliminating all survivors).
2. **Theorem 2:** No finite covering system of $\mathbb{Z}$ exists with distinct moduli $p - 1$ ($p \ge 5$) and $(p - 1)/2$ squarefree (`CERT_sqfree.json`, certified UB `0.976105 < 1` over all primes to $\infty$).
3. **Theorem 3:** No finite covering system of $\mathbb{Z}$ exists with distinct moduli $p - 1$ ($p \ge 5$) and $3 \nmid (p - 1)$ (`CERT_no3.json`, certified UB `0.983553 < 1` to $\infty$).
4. **Theorem 4:** No finite covering system of $\mathbb{Z}$ exists with distinct moduli $p - 1$ ($p \ge 5$) and $4 \nmid (p - 1)$ (`CERT_no4.json`, certified UB `0.766479 < 1` to $\infty$; plus `CERT_no8_no3.json`, UB `0.430760 < 1`).
5. **Theorem 5:** No finite covering system of $\mathbb{Z}$ exists with $5$-smooth moduli $p - 1$ ($p \ge 5$) (exact sum to $10^7$ + Rankin tail $\le 0.938463 < 1$).

## Proof Mechanism & Verification Scope
- **Theorem 1:** Exact residue enumeration over all $9{,}979{,}200$ base residues + 5 cascade steps + deterministic primality verification of all 360 primes $2m_i + 1 < 1.6 \times 10^7$.
- **Theorems 2–4:** Elementary BBMST distortion lemma + Drop-Top-$S$ Lemma + exact prime enumeration up to $N = 2 \times 10^8$ + closed-form Rankin truncation bounds + backward-DP Euler tail + closed-form Rosser–Schoenfeld (1962, Theorem 8 eq. 3.30, constant `1.04`) integral tail to $\infty$ (`R_inf <= 3.239589e-07`), all executed in `scripts/verify_cert.cpp` using strict IEEE-754 `fesetround(FE_UPWARD)` opposite-endpoint interval arithmetic with self-contained certified Taylor-series `iv_log`/`iv_exp`/`iv_pow` (no glibc `libm` rounding trust).
- **Formal Verification Scope:** **Not yet formalized in Lean 4.** Verification rests on deterministic Python (`scripts/verify.py`) and audited strict-directed-rounding C++ (`scripts/verify_cert.cpp`, 0 warnings under `-O2 -frounding-math -Wall -Wextra`).

## Limitations
- Full unrestricted Erdős Problem #273 remains **open**.
- Not formalized in a proof assistant (Lean 4); relies on audited deterministic C++/Python verification.

## References
1. P. Erdős and R. L. Graham, *Old and New Problems and Results in Combinatorial Number Theory* (1980), p. 24; https://www.erdosproblems.com/273.
2. J. B. Rosser and L. Schoenfeld, *Approximate formulas for some functions of prime numbers*, Illinois J. Math. **6** (1962), 64–94, Theorem 8 eq. (3.30).
3. P. Balister, B. Bollobás, R. Morris, J. Sahasrabudhe, and M. Tiba, *On the Erdős covering problem: the density of the uncovered set*, Invent. Math. **230** (2022), 775–814.
4. `veljjanoski`, https://github.com/veljjanoski/erdos273 (Sep 2026); F. Majchrzak, Zenodo doi:10.5281/zenodo.25027823 (Dec 2026).

## Date of Public Disclosure
- Initial public GitHub release (`v1.0.0`): **2026-12-29 UTC**.


## Exact Mathematical Gap Between $S' \setminus \{2\}$ and Full Erdős #273 (`v1.1.0`)
- Because every modulus $p - 1$ ($p \ge 5$ prime) is **even**, congruence classes modulo $p - 1$ never mix even and odd integers. Consequently, a covering system for Erdős Problem #273 is equivalent to **two covering systems of $\mathbb{Z}$ whose modulus sets in $S' = \{(p-1)/2 : p \ge 5\}$ are disjoint** (one scaled by 2 for even residues, one shifted and scaled by 2 for odd residues).
- Our explicit 360-modulus cover $M_{360} \subset S' \setminus \{2\}$ (`COMPLETE_SPRIME_NO2.txt`, $\min m = 3$, $\max m = 7,736,040$, $\sum 1/m = 2.152647$) covers **only one parity** after doubling. It does **not** directly yield two modulus-disjoint covers: it collides with 9 of the 10 moduli of Selfridge's baseline cover $C_0$ and consumes 21 of the 23 moduli in $S' \cap [2, 49]$ (leaving only $\{2, 41\}$). Full Erdős Problem #273 therefore remains **open**.
- **AI & Review Disclosure:** Construction search, strict IEEE-754 `FE_UPWARD` directed-rounding C++ implementation, Python verification, and gap auditing were primarily performed by AI agents under human project organization and maintenance (`Haotian Wang`); this archive contains **no Lean 4 formalization** and has undergone **no external human mathematician peer review**.
