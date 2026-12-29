#if !defined(__GNUC__) || defined(__clang__)
#pragma STDC FENV_ACCESS ON
#endif

#include <algorithm>
#include <cassert>
#include <cfenv>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <limits>
#include <numeric>
#include <string>
#include <utility>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

using namespace std;

// Independent, auditable, zero-truncation-error certificate verifier for BBMST impossibility proofs.
// Uses strict IEEE-754 directed-rounding interval arithmetic (permanent FE_UPWARD with opposite-endpoint
// representation, compiled with -frounding-math) plus self-contained certified Taylor-series log/exp/pow
// (zero reliance on glibc libm rounding accuracy in non-default rounding modes).
//
// Reads CERT_*.json files and independently computes a 100% rigorous upper bound on
//   sum_{q prime} E_{<q}[max(0, (alpha_q - delta_q)/(1 - delta_q))], including:
//   - Exact prime enumeration up to N_sieve = 200,000,000
//   - Exact subtraction-free Drop-Top-S bound (+ certified 1st-moment Rankin bound for m > N_sieve)
//   - Exact 2nd-moment bound (+ certified 2nd-moment Rankin bound for max(m1,m2) > N_sieve, capped by all-int Euler)
//   - Exact outward-rounded Backward-DP all-integers Euler bound for Q_exact < q <= Qbig = 5,000,000
//   - Exact closed-form Rosser-Schoenfeld (1962) Thm 8 (3.30) integral bound for ALL primes q > Qbig to INFINITY.

struct Interval {
    // Opposite-endpoint representation in permanent FE_UPWARD rounding mode:
    // Represents the closed real interval [-neg_lo, hi], i.e., lo() = -neg_lo <= x <= hi.
    double neg_lo;
    double hi;

    double lo() const { return -neg_lo; }

    static Interval exact(double x) { return {-x, x}; }

    static Interval from_int(long long n) {
        assert(n >= -(1LL << 53) && n <= (1LL << 53));
        double d = static_cast<double>(n);
        return {-d, d};
    }

    static Interval hull(double lo_v, double hi_v) {
        assert(lo_v <= hi_v);
        return {-lo_v, hi_v};
    }
};

inline Interval operator+(const Interval& a, const Interval& b) {
    return {a.neg_lo + b.neg_lo, a.hi + b.hi};
}

inline Interval operator-(const Interval& a, const Interval& b) {
    return {a.neg_lo + b.hi, a.hi + b.neg_lo};
}

inline Interval operator-(const Interval& a) {
    return {a.hi, a.neg_lo};
}

inline Interval operator*(const Interval& a, const Interval& b) {
    if (a.neg_lo <= 0.0 && b.neg_lo <= 0.0) {
        // Fast path for non-negative intervals:
        // (-a.lo) * (+b.lo) rounds UP >= -(a.lo * b.lo); a.hi * b.hi rounds UP >= a.hi * b.hi.
        return {a.neg_lo * (-b.neg_lo), a.hi * b.hi};
    }
    double alo = -a.neg_lo, blo = -b.neg_lo;
    double hi1 = a.neg_lo * b.neg_lo; // (-alo)*(-blo) = alo*blo, rounded UP
    double hi2 = alo * b.hi;
    double hi3 = a.hi * blo;
    double hi4 = a.hi * b.hi;
    double nlo1 = a.neg_lo * blo;     // -(alo*blo), rounded UP
    double nlo2 = a.neg_lo * b.hi;    // -(alo*bhi), rounded UP
    double nlo3 = (-a.hi) * blo;      // -(ahi*blo), rounded UP
    double nlo4 = (-a.hi) * b.hi;     // -(ahi*bhi), rounded UP
    return {max({nlo1, nlo2, nlo3, nlo4}), max({hi1, hi2, hi3, hi4})};
}

inline Interval operator/(const Interval& a, const Interval& b) {
    assert(b.neg_lo < 0.0); // Strict positivity of denominator: b.lo() > 0
    double b_lo = -b.neg_lo;
    double b_hi = b.hi;
    if (a.neg_lo <= 0.0) {
        return {a.neg_lo / b_hi, a.hi / b_lo};
    }
    double nlo = (a.neg_lo >= 0.0) ? (a.neg_lo / b_lo) : (a.neg_lo / b_hi);
    double hi = (a.hi >= 0.0) ? (a.hi / b_lo) : (a.hi / b_hi);
    return {nlo, hi};
}

inline Interval iv_add_sym_err(const Interval& x, double err_hi) {
    assert(err_hi >= 0.0);
    return {x.neg_lo + err_hi, x.hi + err_hi};
}

// Certified log((1 + z)/(1 - z)) = 2 * sum_{k=0}^inf z^{2k+1}/(2k+1) for |z| <= 0.2.
static Interval iv_log_from_z(const Interval& z) {
    Interval z2 = z * z;
    assert(z2.hi < 0.05);
    Interval term = z;
    Interval sum = term;
    const int NTERMS = 24;
    for (int k = 1; k <= NTERMS; ++k) {
        term = term * z2;
        sum = sum + term / Interval::from_int(2 * k + 1);
    }
    // Tail: |sum_{k=NTERMS+1}^inf z^{2k+1}/(2k+1)| <= |z|^{2*NTERMS+3} / ((2*NTERMS+3) * (1 - z^2))
    Interval next_pow = term * z2;
    double abs_next = max(next_pow.neg_lo, next_pow.hi);
    Interval rem = Interval::exact(abs_next) /
                   (Interval::from_int(2 * NTERMS + 3) * (Interval::exact(1.0) - z2));
    sum = iv_add_sym_err(sum, rem.hi);
    return Interval::exact(2.0) * sum;
}

static const Interval& iv_ln2() {
    // Exact identity: 2 = (4/3)^2 * (9/8), where z(4/3) = 1/7 and z(9/8) = 1/17.
    static const Interval val =
        Interval::exact(2.0) * iv_log_from_z(Interval::exact(1.0) / Interval::from_int(7)) +
        iv_log_from_z(Interval::exact(1.0) / Interval::from_int(17));
    return val;
}

static Interval iv_log_point(double v) {
    assert(v > 0.0 && isfinite(v));
    int e = 0;
    double m = frexp(v, &e); // Exact: v = m * 2^e, m in [0.5, 1.0)
    if (m < 0.7071067811865475) {
        m *= 2.0; // Exact in IEEE-754
        e -= 1;
    }
    // Now m in [0.7071, 1.4143], so |z| = |(m-1)/(m+1)| < 0.172 and z^2 < 0.03.
    Interval ym = Interval::exact(m);
    Interval z = (ym - Interval::exact(1.0)) / (ym + Interval::exact(1.0));
    return iv_log_from_z(z) + Interval::from_int(e) * iv_ln2();
}

static Interval iv_log(const Interval& x) {
    assert(x.neg_lo < 0.0);
    Interval lo_iv = iv_log_point(x.lo());
    Interval hi_iv = iv_log_point(x.hi);
    return Interval::hull(lo_iv.lo(), hi_iv.hi);
}

static Interval iv_exp_point(double x) {
    assert(isfinite(x));
    long long k = llround(x / 0.6931471805599453);
    Interval r = Interval::exact(x) - Interval::from_int(k) * iv_ln2();
    double ar = max(r.neg_lo, r.hi);
    assert(ar <= 0.5);
    Interval term = Interval::exact(1.0);
    Interval sum = term;
    const int NTERMS = 24;
    for (int n = 1; n <= NTERMS; ++n) {
        term = (term * r) / Interval::from_int(n);
        sum = sum + term;
    }
    // Tail: sum_{n=25}^inf |r|^n / n! <= (|r|^{25} / 25!) / (1 - |r|/26) <= 2 * |r|^{25} / 25!
    Interval ar_iv = Interval::exact(ar);
    Interval rem_term = Interval::exact(1.0);
    for (int n = 1; n <= NTERMS + 1; ++n) {
        rem_term = (rem_term * ar_iv) / Interval::from_int(n);
    }
    Interval rem = Interval::exact(2.0) * rem_term;
    sum = iv_add_sym_err(sum, rem.hi);
    assert(sum.neg_lo < 0.0);
    assert(k >= -1000 && k <= 1000);
    double scaled_nlo = ldexp(sum.neg_lo, static_cast<int>(k));
    double scaled_hi = ldexp(sum.hi, static_cast<int>(k));
    assert(isfinite(scaled_nlo) && isfinite(scaled_hi));
    return {scaled_nlo, scaled_hi};
}

static Interval iv_exp(const Interval& x) {
    Interval lo_iv = iv_exp_point(x.lo());
    Interval hi_iv = iv_exp_point(x.hi);
    return Interval::hull(lo_iv.lo(), hi_iv.hi);
}

static Interval iv_pow(const Interval& base, const Interval& exponent) {
    return iv_exp(exponent * iv_log(base));
}

static void self_test_directed_rounding() {
    assert(fegetround() == FE_UPWARD);
    volatile double one = 1.0, three = 3.0;
    double up = one / three;
    double dn = -((-one) / three);
    assert(dn < up);
    Interval r = Interval::exact(1.0) / Interval::exact(3.0);
    assert(r.lo() == dn && r.hi == up);
    Interval prod = Interval::exact(3.0) * r;
    assert(prod.lo() <= 1.0 && prod.hi >= 1.0 && prod.lo() < prod.hi);
    // Check iv_ln2 and iv_exp(iv_ln2) enclose 2.0 strictly
    Interval e_ln2 = iv_exp(iv_ln2());
    assert(e_ln2.lo() <= 2.0 && e_ln2.hi >= 2.0 && (e_ln2.hi - e_ln2.lo()) < 1e-12);
}

static Interval loc_rankin2(int p, double dp, const Interval& eps, bool is_p2, int p2_mode, bool sqfree_odd, bool forbid_p) {
    if (forbid_p) return Interval::exact(1.0);
    Interval ip = Interval::from_int(p);
    Interval one = Interval::exact(1.0);
    Interval inv1mdp = one / (one - Interval::exact(dp));
    Interval pe = (eps.lo() == 0.0 && eps.hi == 0.0) ? one : iv_pow(ip, eps);
    Interval r = ip / pe;
    if (is_p2) {
        if (p2_mode == 2) return (pe / Interval::exact(2.0)) * inv1mdp;
        else if (p2_mode == 1) {
            return (pe / Interval::exact(2.0) + pe / Interval::exact(4.0) + (pe * pe) / Interval::exact(2.0)) * inv1mdp;
        } else {
            Interval rm1 = r - one;
            Interval pm1 = ip - one;
            Interval s1 = one / rm1 + one / (rm1 * rm1) + one / (pm1 * rm1);
            return s1 * inv1mdp;
        }
    } else {
        if (sqfree_odd) {
            return one + ((Interval::exact(2.0) * pe + one) / ip) * inv1mdp;
        } else {
            Interval rm1 = r - one;
            Interval pm1 = ip - one;
            Interval s1 = one / rm1 + r / (rm1 * rm1) + r / (pm1 * rm1);
            return one + s1 * inv1mdp;
        }
    }
}

static Interval loc_rankin1(int p, double dp, const Interval& eps, bool is_p2, int p2_mode, bool sqfree_odd, bool forbid_p) {
    if (forbid_p) return Interval::exact(1.0);
    Interval ip = Interval::from_int(p);
    Interval one = Interval::exact(1.0);
    Interval inv1mdp = one / (one - Interval::exact(dp));
    if (is_p2) {
        Interval s;
        if (p2_mode == 2) {
            s = iv_pow(Interval::exact(2.0), eps - one);
        } else if (p2_mode == 1) {
            s = iv_pow(Interval::exact(2.0), eps - one) +
                iv_pow(Interval::exact(2.0), Interval::exact(2.0) * eps - Interval::exact(2.0));
        } else {
            s = one / (iv_pow(Interval::exact(2.0), one - eps) - one);
        }
        return s * inv1mdp;
    } else {
        Interval s = sqfree_odd ? iv_pow(ip, eps - one)
                                : (one / (iv_pow(ip, one - eps) - one));
        return one + s * inv1mdp;
    }
}

// Exact closed-form upper bound on sum_{q > B, q prime} (prod_{B < p < q} loc(p, 0.48)) * qf(q) / (4 * 0.48 * 0.52).
// Proof (Rosser-Schoenfeld 1962, Thm 8, eq. (3.30)):
//   For p > B = 5,000,000 and d_p = 0.48:
//     loc(p, 0.48) <= 1 + (3p-1)/(0.52*(p-1)^2) < (1 - 1/p)^{-5.8}.
//   By Rosser-Schoenfeld (1962, "Approximate formulas for some functions of prime numbers",
//   Illinois J. Math. 6, Thm 8, eq. (3.30)), for all x > B >= 286:
//     e^gamma * log(x) * (1 - 1/(2 log^2 x)) < prod_{p <= x} (1 - 1/p)^{-1} < e^gamma * log(x) * (1 + 1/log^2 x).
//   Hence for all x > B = 5,000,000 (log B ~ 15.424948, log^2 B ~ 237.929):
//     prod_{B < p <= x} (1 - 1/p)^{-1} < (log x / log B) * (1 + 1/log^2 B) / (1 - 1/(2 log^2 B)).
//   Raising to the 5.8 power and multiplying by (B / (B - 1))^2 for qf(q) = 1/(q-1)^2 <= (B/(B-1))^2 / q^2 gives:
//     ((1 + 1/log^2 B) / (1 - 1/(2 log^2 B)))^{5.8} * (B/(B-1))^2 = 1.037205... < 1.04.
//   Hence prod_{B < p < q} loc(p, 0.48) * qf(q) < 1.04 * (log q / log B)^6 / q^2.
//   Also 4 * 0.48 * 0.52 = 9984 / 10000 = 0.9984.
//   Since (log x)^6 / x^2 is strictly decreasing for x > e^3 ~ 20.1, summing over ALL integers n > B:
//     sum_{n > B} (log n)^6 / n^2 <= int_B^inf (log x)^6 / x^2 dx = (1 / B) * sum_{k=0}^6 (6!/k!) * (log B)^k.
//   Dividing by L^6 (where L = log B) gives the closed-form identity:
//     R_gt_B <= (1.04 / (0.9984 * B)) * sum_{k=0}^6 (6!/k!) / L^{6-k}.
static Interval analytic_tail_to_inf(int B) {
    assert(B >= 5000000);
    Interval L = iv_log(Interval::from_int(B));
    Interval L2 = L * L;
    // Explicitly verify at runtime that ((1 + 1/L^2)/(1 - 1/(2 L^2)))^{5.8} * (B/(B-1))^2 < 1.04!
    Interval one = Interval::exact(1.0);
    Interval rs_ratio = (one + one / L2) / (one - one / (Interval::exact(2.0) * L2));
    Interval rs_pow = iv_pow(rs_ratio, Interval::from_int(58) / Interval::from_int(10));
    Interval b_ratio = Interval::from_int(B) / Interval::from_int(B - 1);
    Interval rs_const = rs_pow * b_ratio * b_ratio;
    Interval c104 = Interval::from_int(104) / Interval::from_int(100);
    assert(rs_const.hi < c104.lo());

    // Evaluate sum_{k=0}^6 (6!/k!) / L^{6-k} = sum_{j=0}^6 (6!/(6-j)!) / L^j
    Interval invL = one / L;
    Interval invL_pow = one;
    Interval poly_over_L6 = Interval::exact(0.0);
    const long long coeffs[7] = {1, 6, 30, 120, 360, 720, 720}; // 6! / (6-j)! for j = 0..6
    for (int j = 0; j <= 6; ++j) {
        poly_over_L6 = poly_over_L6 + Interval::from_int(coeffs[j]) * invL_pow;
        invL_pow = invL_pow * invL;
    }
    Interval denom = (Interval::from_int(9984) / Interval::from_int(10000)) * Interval::from_int(B);
    return (c104 / denom) * poly_over_L6;
}

int main(int argc, char** argv) {
    if (argc < 2) {
        cerr << "Usage: verify_cert <cert1.json> ...\n";
        return 1;
    }
    if (fesetround(FE_UPWARD) != 0) {
        cerr << "FATAL: fesetround(FE_UPWARD) failed!\n";
        return 1;
    }
    self_test_directed_rounding();

    const int N_sieve = 200000000;
    const int Qbig = 5000000;

    vector<uint8_t> is_comp((N_sieve + 4) / 2, 0);
    for (long long i = 3; i * i <= N_sieve + 2; i += 2) {
        if (!is_comp[i >> 1]) {
            for (long long j = i * i; j <= N_sieve + 2; j += 2 * i)
                is_comp[j >> 1] = 1;
        }
    }
    vector<int> primes_big = {2};
    primes_big.reserve(400000);
    for (int i = 3; i <= Qbig + 2; i += 2)
        if (!is_comp[i >> 1]) primes_big.push_back(i);

    const int Qmax = 400;
    vector<int> qs_all;
    for (int p : primes_big) {
        if (p <= Qmax) qs_all.push_back(p);
        else break;
    }
    int NQ = static_cast<int>(qs_all.size());

    struct ModEntry {
        int m, qp, rem;
        uint8_t qi;
        bool sqfree_half;
        uint8_t v2;
        vector<uint8_t> r_pidx;
    };
    vector<vector<ModEntry>> all_Dq(NQ);
#ifdef _OPENMP
    #pragma omp parallel num_threads(4)
#endif
    {
        vector<vector<ModEntry>> loc(NQ);
#ifdef _OPENMP
        #pragma omp for schedule(dynamic, 100000)
#endif
        for (int p = 5; p <= N_sieve + 1; p += 2) {
            if (is_comp[p >> 1]) continue;
            int m = p - 1, x = m;
            uint8_t v2 = 0;
            while ((x & 1) == 0) { x >>= 1; v2++; }
            bool sqf = (v2 <= 2);
            int max_qi = 0, qp = (x == 1) ? m : 1;
            vector<uint8_t> pf;
            pf.push_back(0);
            for (int qi = 1; qi < NQ && x > 1; ++qi) {
                int q = qs_all[qi];
                if (q * q > x) {
                    if (x <= Qmax) {
                        auto it = lower_bound(qs_all.begin(), qs_all.end(), x);
                        int xi = static_cast<int>(it - qs_all.begin());
                        max_qi = xi;
                        qp = x;
                        pf.push_back(static_cast<uint8_t>(xi));
                        x = 1;
                    }
                    break;
                }
                if (x % q == 0) {
                    int cnt = 0, qpw = 1;
                    while (x % q == 0) { x /= q; cnt++; qpw *= q; }
                    if (cnt > 1) sqf = false;
                    max_qi = qi;
                    qp = qpw;
                    pf.push_back(static_cast<uint8_t>(qi));
                }
            }
            if (x == 1) {
                if (max_qi > 0) pf.pop_back();
                else pf.clear();
                loc[max_qi].push_back({m, qp, m / qp, static_cast<uint8_t>(max_qi), sqf, v2, std::move(pf)});
            }
        }
#ifdef _OPENMP
        #pragma omp critical
#endif
        for (int qi = 0; qi < NQ; ++qi)
            all_Dq[qi].insert(all_Dq[qi].end(), make_move_iterator(loc[qi].begin()), make_move_iterator(loc[qi].end()));
    }
    for (int qi = 0; qi < NQ; ++qi)
        sort(all_Dq[qi].begin(), all_Dq[qi].end(), [](const ModEntry& a, const ModEntry& b) { return a.m < b.m; });

    Interval R_inf = analytic_tail_to_inf(Qbig);
    printf("Closed-form Rosser-Schoenfeld Thm 8 (3.30) integral tail (>%d to inf): R_inf <= %.6e\n", Qbig, R_inf.hi);

    // Exact rational Rankin parameters eps_num / 100
    vector<int> eps_nums = {1, 2, 4, 7, 10, 14, 18, 22, 26, 30, 35, 40};
    int NE = static_cast<int>(eps_nums.size());
    vector<Interval> eps_iv(NE);
    for (int ei = 0; ei < NE; ++ei) {
        eps_iv[ei] = Interval::from_int(eps_nums[ei]) / Interval::from_int(100);
    }

    for (int argi = 1; argi < argc; ++argi) {
        ifstream fin(argv[argi]);
        assert(fin.good());
        string txt((istreambuf_iterator<char>(fin)), istreambuf_iterator<char>());
        auto get_str = [&](const string& k) {
            auto p = txt.find("\"" + k + "\"");
            assert(p != string::npos);
            p = txt.find("\"", txt.find(":", p)) + 1;
            return txt.substr(p, txt.find("\"", p) - p);
        };
        auto get_int = [&](const string& k) {
            auto p = txt.find("\"" + k + "\"");
            assert(p != string::npos);
            p = txt.find(":", p) + 1;
            return stoi(txt.substr(p));
        };
        auto get_bool = [&](const string& k) {
            auto p = txt.find("\"" + k + "\"");
            assert(p != string::npos);
            p = txt.find(":", p) + 1;
            return txt.substr(p, 10).find("true") != string::npos;
        };
        string name = get_str("name");
        int Q_exact = get_int("Q_exact");
        bool no3 = get_bool("no3"), no5 = get_bool("no5"), sqfree_odd = get_bool("sqfree_odd");
        int p2_mode = get_int("p2_mode");
        assert(p2_mode >= 0 && p2_mode <= 2);
        int NP = 0;
        while (NP < NQ && qs_all[NP] <= Q_exact) NP++;
        vector<double> d(NP, 0.0);
        auto dp_pos = txt.find("\"deltas\"");
        assert(dp_pos != string::npos);
        for (int qi = 0; qi < NP; ++qi) {
            string key = "\"" + to_string(qs_all[qi]) + "\"";
            auto p = txt.find(key, dp_pos);
            assert(p != string::npos);
            p = txt.find(":", p) + 1;
            d[qi] = stod(txt.substr(p));
            assert(d[qi] >= 0.0 && d[qi] < 1.0);
        }

        // Exact outward-rounded backward-DP tail starting from certified R_inf (to infinity!)
        Interval R = R_inf;
        vector<int> tqs;
        for (int q : primes_big) {
            if (q > Q_exact && q <= Qbig) tqs.push_back(q);
            else if (q > Qbig) break;
        }
        Interval one = Interval::exact(1.0);
        for (int i = static_cast<int>(tqs.size()) - 1; i >= 0; --i) {
            int q = tqs[i];
            if ((q == 3 && no3) || (q == 5 && no5)) continue;
            Interval qf = sqfree_odd ? (one / (Interval::from_int(q) * Interval::from_int(q)))
                                     : (one / (Interval::from_int(q - 1) * Interval::from_int(q - 1)));
            Interval c_q = sqfree_odd ? (Interval::exact(3.0) / Interval::from_int(q))
                                      : (Interval::from_int(3LL * q - 1) / (Interval::from_int(q - 1) * Interval::from_int(q - 1)));
            // Heuristic free parameter d_opt in (0, 1); BBMST inequality holds for ANY d_opt in (0, 1).
            double A = c_q.hi * R.hi, B_c = qf.hi * 0.5, C = -qf.hi * 0.25;
            double disc = max(0.0, B_c * B_c - 4.0 * A * C);
            double d_opt = (A > 1e-18) ? ((-B_c + sqrt(disc)) / (2.0 * A)) : 0.5;
            d_opt = max(1e-6, min(0.5, d_opt));
            assert(d_opt > 0.0 && d_opt < 1.0);
            Interval d_iv = Interval::exact(d_opt);
            Interval om_d = one - d_iv;
            R = qf / (Interval::exact(4.0) * d_iv * om_d) + (one + c_q / om_d) * R;
        }

        vector<Interval> inv1md(NP, one);
        for (int i = 0; i < NP; ++i) inv1md[i] = one / (one - Interval::exact(d[i]));

        vector<Interval> ep0(NP + 1, one);
        vector<vector<Interval>> ep2_eps(NP + 1, vector<Interval>(NE, one));
        vector<vector<Interval>> ep1_eps(NP + 1, vector<Interval>(NE, one));
        Interval zero = Interval::exact(0.0);
        for (int qi = 0; qi < NP; ++qi) {
            int q = qs_all[qi];
            bool fq = (q == 3 && no3) || (q == 5 && no5);
            ep0[qi + 1] = ep0[qi] * loc_rankin2(q, d[qi], zero, qi == 0, p2_mode, sqfree_odd, fq);
            for (int ei = 0; ei < NE; ++ei) {
                ep2_eps[qi + 1][ei] = ep2_eps[qi][ei] * loc_rankin2(q, d[qi], eps_iv[ei], qi == 0, p2_mode, sqfree_odd, fq);
                ep1_eps[qi + 1][ei] = ep1_eps[qi][ei] * loc_rankin1(q, d[qi], eps_iv[ei], qi == 0, p2_mode, sqfree_odd, fq);
            }
        }

        vector<Interval> Nsieve_neg_eps(NE);
        for (int ei = 0; ei < NE; ++ei) {
            Nsieve_neg_eps[ei] = iv_pow(Interval::from_int(N_sieve), -eps_iv[ei]);
        }

        vector<double> pql(NP, 0.0);
#ifdef _OPENMP
        #pragma omp parallel num_threads(4)
#endif
        {
            assert(fesetround(FE_UPWARD) == 0);
            assert(fegetround() == FE_UPWARD);
#ifdef _OPENMP
            #pragma omp for schedule(dynamic, 1)
#endif
            for (int qi = 0; qi < NP; ++qi) {
                int q = qs_all[qi];
                bool fq = (q == 3 && no3) || (q == 5 && no5);
                if (fq) continue;
                vector<ModEntry> v;
                for (const auto& e : all_Dq[qi]) {
                    if (p2_mode == 2 && e.v2 >= 2) continue;
                    if (p2_mode == 1 && e.v2 >= 3) continue;
                    if (sqfree_odd && !e.sqfree_half) continue;
                    bool bad = false;
                    for (uint8_t pi : e.r_pidx)
                        if ((pi == 1 && no3) || (pi == 2 && no5)) { bad = true; break; }
                    if (!bad) v.push_back(e);
                }
                double dq = d[qi];
                Interval dq_iv = Interval::exact(dq);
                Interval om_dq = one - dq_iv;
                int n = static_cast<int>(v.size());
                if (qi == 0) {
                    Interval e1 = (p2_mode == 0) ? (Interval::exact(2.0) / Interval::from_int(N_sieve)) : zero;
                    for (const auto& e : v) e1 = e1 + one / Interval::from_int(e.m);
                    Interval num = e1 - dq_iv;
                    pql[0] = (num.hi > 0.0) ? (num / om_dq).hi : 0.0;
                    continue;
                }
                vector<Interval> Dr(n, one);
                for (int i = 0; i < n; ++i) {
                    Interval dr = one;
                    for (uint8_t pi : v[i].r_pidx) dr = dr * inv1md[pi];
                    Dr[i] = dr;
                }
                double best_rk1_hi = 1e18;
                if (sqfree_odd && q <= 19) {
                    assert(p2_mode >= 1); // Guarantees max 19-smooth modulus <= 4*3*5*7*11*13*17*19 = 38,798,760 < N_sieve
                    best_rk1_hi = 0.0;
                } else {
                    for (int ei = 0; ei < NE; ++ei) {
                        const Interval& eps = eps_iv[ei];
                        Interval q1 = sqfree_odd ? iv_pow(Interval::from_int(q), eps - one)
                                                 : (one / (iv_pow(Interval::from_int(q), one - eps) - one));
                        Interval rk1 = Nsieve_neg_eps[ei] * ep1_eps[qi][ei] * q1;
                        if (rk1.hi < best_rk1_hi) best_rk1_hi = rk1.hi;
                    }
                }
                // Subtraction-free Drop-Top-S bound: select S with certified sum_{i in S} 1/qp_i <= dq,
                // then sum Dr[i]/m_i ONLY over i not in S!
                vector<uint8_t> in_S(n, 0);
                if (dq > 1e-12 && n > 0) {
                    vector<pair<double, int>> ord(n);
                    for (int i = 0; i < n; ++i) ord[i] = {Dr[i].hi / static_cast<double>(v[i].rem), i};
                    int ktop = min(n, 40);
                    partial_sort(ord.begin(), ord.begin() + ktop, ord.end(), greater<>());
                    Interval used_d = zero;
                    for (int k = 0; k < ktop; ++k) {
                        int i = ord[k].second;
                        Interval nxt_d = used_d + one / Interval::from_int(v[i].qp);
                        if (nxt_d.hi <= dq) {
                            used_d = nxt_d;
                            in_S[i] = 1;
                        }
                    }
                }
                Interval e1_rem = zero;
                for (int i = 0; i < n; ++i) {
                    if (!in_S[i]) e1_rem = e1_rem + Dr[i] / Interval::from_int(v[i].m);
                }
                double b_drop_hi = ((e1_rem + Interval::exact(best_rk1_hi)) / om_dq).hi;

                Interval qf0 = sqfree_odd ? (one / (Interval::from_int(q) * Interval::from_int(q)))
                                          : (one / (Interval::from_int(q - 1) * Interval::from_int(q - 1)));
                Interval e2_all = ep0[qi] * qf0;
                Interval denom_2nd = Interval::exact(4.0) * dq_iv * om_dq;
                double b2_hi = (dq > 1e-12) ? (e2_all / denom_2nd).hi : 1e18;
                if (dq > 1e-12) {
                    double best_rk2_hi = 1e18;
                    if (sqfree_odd && q <= 19) {
                        assert(p2_mode >= 1); // Guarantees max 19-smooth modulus <= 4*3*5*7*11*13*17*19 = 38,798,760 < N_sieve
                        best_rk2_hi = 0.0;
                    } else {
                        for (int ei = 0; ei < NE; ++ei) {
                            const Interval& eps = eps_iv[ei];
                            Interval qf_eps = sqfree_odd
                                ? (iv_pow(Interval::from_int(q), eps - one) / Interval::from_int(q))
                                : ((one / (iv_pow(Interval::from_int(q), one - eps) - one)) / Interval::from_int(q - 1));
                            Interval rk2 = Interval::exact(2.0) * Nsieve_neg_eps[ei] * ep2_eps[qi][ei] * qf_eps;
                            if (rk2.hi < best_rk2_hi) best_rk2_hi = rk2.hi;
                        }
                    }
                    if (best_rk2_hi < e2_all.hi && (Interval::exact(best_rk2_hi) / denom_2nd).hi < b_drop_hi) {
                        Interval e2_pr = zero;
                        for (int i = 0; i < n; ++i) {
                            Interval d_diag = Interval::from_int(v[i].qp) * Interval::from_int(v[i].qp) * Interval::from_int(v[i].rem);
                            e2_pr = e2_pr + Dr[i] / d_diag;
                            const auto& pi = v[i].r_pidx;
                            for (int j = i + 1; j < n; ++j) {
                                int g = std::gcd(v[i].rem, v[j].rem);
                                Interval l = Interval::from_int(v[i].rem / g) * Interval::from_int(v[j].rem);
                                // Exact union product D_r(lcm(rem_i, rem_j)) = Dr[i] * prod_{p in pj \ pi} inv1md[p]
                                Interval Dunion = Dr[i];
                                const auto& pj = v[j].r_pidx;
                                size_t a = 0, b = 0;
                                while (b < pj.size()) {
                                    while (a < pi.size() && pi[a] < pj[b]) ++a;
                                    if (a < pi.size() && pi[a] == pj[b]) { ++a; ++b; }
                                    else { Dunion = Dunion * inv1md[pj[b]]; ++b; }
                                }
                                Interval d_pair = Interval::from_int(v[i].qp) * Interval::from_int(v[j].qp) * l;
                                e2_pr = e2_pr + (Interval::exact(2.0) * Dunion) / d_pair;
                            }
                        }
                        double e2_comb_hi = min(e2_all.hi, (e2_pr + Interval::exact(best_rk2_hi)).hi);
                        b2_hi = (Interval::exact(e2_comb_hi) / denom_2nd).hi;
                    }
                }
                pql[qi] = min(b_drop_hi, b2_hi);
            }
        }
        assert(fegetround() == FE_UPWARD);
        double sum_q_hi = 0.0;
        for (double x : pql) sum_q_hi += x; // Rounded UP in FE_UPWARD
        double tot_tail_hi = (ep0[NP] * R).hi;
        double total_hi = sum_q_hi + tot_tail_hi; // Rounded UP in FE_UPWARD
        printf("VERIFIED %-24s | sum(q<=%3d)<=%.6f + tail(>Qex to inf)<=%.6f | CERTIFIED_UB = %.6f < 1.0: %s\n",
               name.c_str(), Q_exact, sum_q_hi, tot_tail_hi, total_hi, (total_hi < 1.0 ? "PASS" : "FAIL"));
        if (total_hi >= 1.0) return 2;
    }
    return 0;
}
