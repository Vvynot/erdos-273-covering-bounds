# Changelog

## [1.1.0] - 2026-12-30
- Added explicit mathematical documentation in `RESULTS.md` and `.zenodo.json` explaining why a single `(p-1)/2` covering system does not directly yield the two modulus-disjoint coverings required for full Erdős Problem #273 (`M_360` collides with 9/10 of `C_0` and consumes 21/23 of `S' ∩ [2, 49]`).
- Updated `AUTHORS.md` and metadata to transparently state AI-agent construction/verification/auditing under human project organization and maintenance (`Haotian Wang`), with no Lean 4 formalization and no external human mathematician peer review.

## [1.0.2] - 2026-12-30
- Transferred repository from `Vvynot/erdos-273-covering-bounds` to `VyMath/erdos-273-covering-bounds` (GitHub permanently redirects the original URL; full commit and prior release history preserved unchanged).
- Added `.zenodo.json` (`upload_type: "software"`, MIT license, scope boundaries, provenance, and AI-role disclosure) and updated `CITATION.cff` / `README.md` / `REPRODUCIBILITY.md` to canonical `VyMath` URLs for permanent Zenodo DOI archival.
- Regenerated `SHA256SUMS`. No changes to Lean 4 proofs, C++ provers/verifiers, or mathematical theorems.

## [1.0.0] - 2026-12-29
- Initial public archival release:
  - Explicit 360-modulus covering system for $S' \setminus \{2\}$ (`scripts/COMPLETE_SPRIME_NO2.txt`, `COMPLETE_SPRIME_NO2_PROOF.json`).
  - Hardened strict IEEE-754 `FE_UPWARD` directed-rounding interval verifier (`scripts/verify_cert.cpp`, 0 warnings, Rosser–Schoenfeld constant `1.04`, `assert(p2_mode >= 1)`) and four unbounded-smoothness certificates (`CERT_sqfree.json`, `CERT_no3.json`, `CERT_no4.json`, `CERT_no8_no3.json`).
  - Standardized 10-file evidence suite, clean-room verification log, and GitHub Actions CI.

## [1.0.1] - 2026-12-29
- Replaced machine-specific shebang in `scripts/verify.py` with portable `#!/usr/bin/env python3` and updated `SHA256SUMS`.
