# Changelog

## [1.0.0] - 2026-12-29
- Initial public archival release:
  - Explicit 360-modulus covering system for $S' \setminus \{2\}$ (`scripts/COMPLETE_SPRIME_NO2.txt`, `COMPLETE_SPRIME_NO2_PROOF.json`).
  - Hardened strict IEEE-754 `FE_UPWARD` directed-rounding interval verifier (`scripts/verify_cert.cpp`, 0 warnings, Rosser–Schoenfeld constant `1.04`, `assert(p2_mode >= 1)`) and four unbounded-smoothness certificates (`CERT_sqfree.json`, `CERT_no3.json`, `CERT_no4.json`, `CERT_no8_no3.json`).
  - Standardized 10-file evidence suite, clean-room verification log, and GitHub Actions CI.
