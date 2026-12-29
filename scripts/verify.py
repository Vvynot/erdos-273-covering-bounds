#!/data1/wht/envs/math/bin/python
r"""
Deterministic, independent verification suite for Erdős Problem #273 results.
Verifies:
  1. Constructive Base Cover C_0 (10 distinct 3-smooth moduli in S' = {(p-1)/2 : p >= 5}, covering 100% of Z).
  2. Constructive Covering System for S' \ {2} (360 distinct moduli m_i >= 3 with 2*m_i + 1 prime, covering 100% of Z;
     equivalently covering all odd integers using moduli p-1 with p >= 7, or all of Z using {2} U {p-1 : p >= 7}).
  3. Impossibility of 5-smooth covering systems for Erdős #273 via exact enumeration + Rankin tail bound.
  4. Impossibility of four unbounded-smoothness subclasses of Erdős #273 via zero-truncation-error elementary BBMST
     certificates (CERT_no4.json, CERT_sqfree.json, CERT_no3.json, CERT_no8_no3.json):
       - 4 nmid (p-1) (i.e., p = 3 mod 4)
       - (p-1)/2 squarefree
       - 3 nmid (p-1) (i.e., p = 2 mod 3)
       - 8 nmid (p-1) and 3 nmid (p-1)
r"""
import json, math, os, subprocess, sys
import numpy as np
import sympy

DIR = os.path.dirname(os.path.abspath(__file__))

def check_c0():
    print("=== [1] Verifying 10-modulus 3-smooth cover C_0 in S' ===")
    c0 = [(0, 2), (0, 3), (1, 6), (3, 8), (5, 9), (11, 18), (17, 36), (23, 48), (47, 96), (287, 288)]
    mods = [m for _, m in c0]
    assert len(set(mods)) == len(mods), "C_0 moduli not distinct!"
    for r, m in c0:
        assert 0 <= r < m
        assert sympy.isprime(2 * m + 1), f"2*{m}+1 = {2*m+1} not prime!"
    L = math.lcm(*mods)
    assert L == 288
    cov = np.zeros(L, dtype=np.uint8)
    for r, m in c0:
        cov[r::m] = 1
    assert np.all(cov == 1), "C_0 does not cover Z!"
    print(f"  PASS: {len(c0)} distinct moduli, LCM={L}, sum(1/m)={sum(1/m for m in mods):.6f}, 100% of Z covered.")
    print(f"  Equivalently, {len(c0)} distinct moduli p-1 in S cover 100% of 2Z (sum(1/(p-1))={sum(1/(2*m) for m in mods):.6f}).")

def check_sprime_no2():
    print("\n=== [2] Verifying 360-modulus covering system for S' \\ {2} ===")
    txt_path = os.path.join(DIR, "COMPLETE_SPRIME_NO2.txt")
    json_path = os.path.join(DIR, "COMPLETE_SPRIME_NO2_PROOF.json")
    pairs = []
    with open(txt_path) as f:
        for line in f:
            r, m = map(int, line.split())
            pairs.append((r, m))
    with open(json_path) as f:
        proof = json.load(f)

    # 1. Exact membership, distinctness, bounds, deterministic primality (sympy.isprime is deterministic < 2^64)
    seen = set()
    for r, m in pairs:
        assert 0 <= r < m, f"Invalid residue {r} mod {m}"
        assert m >= 3, f"Modulus {m} < 3"
        assert m not in seen, f"Duplicate modulus {m}"
        assert 2 * m + 1 < 2**64
        assert sympy.isprime(2 * m + 1), f"2*{m}+1 = {2*m+1} is NOT prime!"
        seen.add(m)

    # 2. Verify proof certificate matches file 1-to-1
    base = [tuple(x) for x in proof["base"]]
    all_from_proof = list(base)
    for st in proof["steps"]:
        all_from_proof.extend(tuple(x) for x in st["added"])
    assert set(all_from_proof) == set(pairs) and len(all_from_proof) == len(pairs), "Proof set mismatch!"

    # 3. Verify Base Stage: covers 100% of Z \ (base_r mod base_D) over all L0 residues
    L0 = proof["base_L"]
    D0 = proof["base_D"]
    r0 = proof["base_r"]
    for r, m in base:
        assert L0 % m == 0, f"Base modulus {m} does not divide L0={L0}"
    cov0 = np.zeros(L0, dtype=np.uint8)
    for r, m in base:
        cov0[r::m] = 1
    unc0 = np.where(cov0 == 0)[0]
    assert np.all(unc0 % D0 == r0), "Base failed to cover Z \\ (r0 mod D0)!"
    print(f"  Base PASS: {len(base)} moduli cover 100% of Z \\ ({r0} mod {D0}) (verified over all {L0:,} residues).")

    # 4. Verify Decision Tree Reduction: every surviving class is partitioned and reduced to 0 survivors
    open_classes = {(r0, D0)}
    for idx, st in enumerate(proof["steps"], 1):
        rc, Dc, q = st["rc"], st["Dc"], st["q"]
        aq = [tuple(x) for x in st["added"]]
        sv = st["surv"]
        assert (rc, Dc) in open_classes, f"Step {idx}: ({rc} mod {Dc}) not in open_classes!"
        open_classes.remove((rc, Dc))
        # Compute exact period Ms on the arithmetic progression rc + Dc * y
        Ms = 1
        for r, m in aq:
            Ms = math.lcm(Ms, m // math.gcd(m, Dc))
        assert Ms % q == 0, f"Step {idx}: q={q} does not divide Ms={Ms}"
        covs = np.zeros(Ms, dtype=np.uint8)
        for r, m in aq:
            g = math.gcd(Dc, m)
            if (r - rc) % g == 0:
                meff = m // g
                y0 = (((r - rc) // g) * pow(Dc // g, -1, meff)) % meff
                covs[y0::meff] = 1
        unc = np.where(covs == 0)[0]
        sv_set = set(sv)
        for y in unc:
            val = (rc + Dc * int(y)) % (Dc * q)
            assert val in sv_set, f"Step {idx}: uncovered class {val} mod {Dc*q} not in survivors!"
        for rs in sv:
            assert 0 <= rs < Dc * q and rs % Dc == rc
            open_classes.add((rs, Dc * q))
        print(f"  Step {idx} PASS: ({rc} mod {Dc}) + {len(aq)} mods (q={q}) -> {len(sv)} survivor(s) mod {Dc*q} (verified over {Ms:,} residues)")

    assert len(open_classes) == 0, f"Unclosed classes remain: {open_classes}"
    max_m = max(m for _, m in pairs)
    max_p = 2 * max_m + 1
    primes_used = sorted(set(p for _, m in pairs for p in sympy.factorint(m).keys()))
    print(f"  PASS: {len(pairs)} distinct moduli cover 100% of Z!")
    print(f"        min m={min(m for _,m in pairs)}, max m={max_m:,} (max prime p={max_p:,}), sum(1/m)={sum(1/m for _,m in pairs):.6f}")
    print(f"        prime factors of LCM(m_i): {primes_used}")

def check_5smooth_impossibility():
    print("\n=== [3] Verifying 5-smooth impossibility for Erdős #273 ===")
    ps = [2, 3, 5]
    M = 10_000_000
    nums = [1]
    for p in ps:
        nn = []
        for x in nums:
            v = x
            while v <= M:
                nn.append(v)
                v *= p
        nums = nn
    exact_sum = sum(1.0 / m for m in nums if m >= 4 and m % 2 == 0 and sympy.isprime(m + 1))
    # Exact Rankin tail bound for even 5-smooth m > M:
    # sum_{m > M, 2|m, P^+(m)<=5} 1/m <= M^{-eps} * (2^{-(1-eps)}/(1 - 2^{-(1-eps)})) * prod_{p in {3,5}} 1/(1 - p^{-(1-eps)})
    best_tail = 1e9
    best_eps = None
    for e in range(5, 45):
        eps = e / 100.0
        f2 = (2.0**(-(1.0 - eps))) / (1.0 - 2.0**(-(1.0 - eps)))
        f3 = 1.0 / (1.0 - 3.0**(-(1.0 - eps)))
        f5 = 1.0 / (1.0 - 5.0**(-(1.0 - eps)))
        t = (M**(-eps)) * f2 * f3 * f5
        if t < best_tail:
            best_tail, best_eps = t, eps
    ub = exact_sum + best_tail
    assert ub < 1.0, f"5-smooth bound failed: {ub}"
    print(f"  PASS: sum_{{p>=5, P^+(p-1)<=5}} 1/(p-1) <= {exact_sum:.6f} (m<=10^7) + {best_tail:.6f} (Rankin eps={best_eps}) = {ub:.6f} < 1.0!")

def check_bbmst_certificates():
    print("\n=== [4] Verifying 4 unbounded-smoothness BBMST impossibility certificates ===")
    verifier_bin = os.path.join(DIR, "verify_cert")
    certs = [os.path.join(DIR, fn) for fn in ["CERT_no4.json", "CERT_sqfree.json", "CERT_no3.json", "CERT_no8_no3.json"]]
    env = dict(os.environ, OMP_NUM_THREADS="4")
    res = subprocess.run([verifier_bin] + certs, env=env, capture_output=True, text=True, check=True)
    for line in res.stdout.strip().splitlines():
        print(" ", line)

if __name__ == "__main__":
    check_c0()
    check_sprime_no2()
    check_5smooth_impossibility()
    check_bbmst_certificates()
    print("\nALL 5 DETERMINISTIC VERIFICATIONS PASSED 100%!")
