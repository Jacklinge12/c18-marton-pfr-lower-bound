#!/usr/bin/env python3
"""Program B: exact big-integer and asymptotic check of the C18 lower bound 2 (standard library only).

The sets are A = B1 u B2 inside F_2^m x F_2^k, with
    B1 = {(x, 0) : |x| <= r},        B2 = {(x, y) : |x| <= w, y arbitrary},   0 <= w <= r.
Closed formulas (proved in README.md):
    |A|   = V(m, r) + V(m, w) (2^k - 1)
    |A+A| = V(m, r+w) 2^k + V(m, 2r) - V(m, r+w)              (radii capped at m)
    N(A) >= min over s1 + s2 = n - h, s1 <= m, s2 <= k of
             V(s1, r) + V(s1, w) (2^s2 - 1),       n = m + k,  h = floor(log2 |A|)
where V(s, a) = sum_{j <= a} binom(s, j).  N(A) is the least number of cosets of one
subspace H with |H| <= |A| that cover A.  The program:
  1. reproduces every number in instances.txt from these formulas;
  2. for the family r = floor((1/2 - eta) m), k = m - floor(log2 V(m, r)), w = k,
     prints a rigorous lower bound for log N(A) / log K (K = |A+A| / |A|) at growing m
     and the limit c(eta) = 2 delta / (2 delta - g), which tends to 2 as eta -> 0;
  3. runs bad examples that must fail.

Run:  python3 verify.py [instances.txt]
"""
import math
import sys
from fractions import Fraction


# ---------- exact counting ----------

def ball_volumes(m, radii):
    """{a: V(m, a)} for the requested radii a >= 0 (capped at m), in one pass over binomials."""
    caps = {a: min(a, m) for a in radii}
    assert min(caps.values()) >= 0
    want = set(caps.values())
    out = {}
    c, acc = 1, 0                     # c = binom(m, j)
    for j in range(max(want) + 1):
        acc += c
        if j in want:
            out[j] = acc
        c = c * (m - j) // (j + 1)
    return {a: out[caps[a]] for a in radii}


def V(s, a):
    if a < 0:
        return 0
    return sum(math.comb(s, j) for j in range(0, min(a, s) + 1))


def exact_quantities(m, k, r, w):
    assert 0 <= w <= r <= m and k >= 0
    vols = ball_volumes(m, [r, w, r + w, 2 * r])
    size_a = vols[r] + vols[w] * (2 ** k - 1)
    size_aa = vols[r + w] * 2 ** k + vols[2 * r] - vols[r + w]
    n = m + k
    h = size_a.bit_length() - 1
    t = n - h
    best = None
    for s1 in range(max(0, t - k), min(m, t) + 1):
        s2 = t - s1
        if r >= s1:
            v_r = 2 ** s1
        else:
            v_r = V(s1, r)
        v_w = 2 ** s1 if w >= s1 else V(s1, w)
        val = v_r + v_w * (2 ** s2 - 1)
        if best is None or val < best:
            best = val
    return size_a, size_aa, best, n, h


# ---------- rigorous logarithms ----------

def log2_interval(x):
    """Interval [lo, hi] containing log2(x) for a positive integer x."""
    assert x > 0
    e = max(0, x.bit_length() - 60)
    top = x >> e
    lo = math.log2(top) + e
    hi = math.log2(top + 1) + e if e else math.log2(top)
    eps = 1e-9 * (1 + abs(hi))
    return lo - eps, hi + eps


def ratio_lower_bound(size_a, size_aa, nlb):
    """Rigorous lower bound on log2(nlb) / log2(|A+A| / |A|)."""
    n_lo, _ = log2_interval(nlb)
    _, aa_hi = log2_interval(size_aa)
    a_lo, _ = log2_interval(size_a)
    return n_lo / (aa_hi - a_lo)


# ---------- the family and its limit ----------

def H(p):
    if p <= 0 or p >= 1:
        return 0.0
    return -p * math.log2(p) - (1 - p) * math.log2(1 - p)


def family(eta, m):
    r = math.floor((Fraction(1, 2) - Fraction(eta)) * m)
    k = m - (ball_volumes(m, [r])[r].bit_length() - 1)
    return m, k, r, k


def limit_ratio(eta):
    delta = 1 - H(0.5 - eta)
    g = 1 - H(0.5 - eta + delta)
    return 2 * delta / (2 * delta - g)


def gt2009_ball_ratio(alpha):
    """Green-Tao 2009 exponent for a Hamming ball of radius alpha n."""
    b = 1 - H(alpha)
    return b * H(alpha / b) / (H(2 * alpha) - H(alpha))


# ---------- data file ----------

def read_instances(path):
    small, large = [], []
    with open(path) as f:
        for line in f:
            parts = line.split("#", 1)[0].split()
            if not parts:
                continue
            if parts[0] == "small":
                small.append(tuple(int(v) for v in parts[1:8]))
            elif parts[0] == "large":
                large.append((parts[1], int(parts[2]), int(parts[3]), int(parts[4]),
                              int(parts[5]), Fraction(parts[6])))
    return small, large


def main():
    path = sys.argv[1] if len(sys.argv) > 1 else "instances.txt"
    small, large = read_instances(path)
    failures = 0

    print("1. small instances (formulas vs file; brute_force.py checks the same lines from the sets)")
    for m, k, r, w, sa, saa, nlb in small:
        got = exact_quantities(m, k, r, w)[:3]
        ok = got == (sa, saa, nlb)
        failures += not ok
        print(f"   m={m} k={k} r={r} w={w}: {got} {'OK' if ok else 'MISMATCH ' + str((sa, saa, nlb))}")

    print("2. the family r = floor((1/2-eta)m), k = w = m - floor(log2 V(m,r))")
    for eta_s, m, k, r, w, claim in large:
        fam = family(Fraction(eta_s), m)
        if fam != (m, k, r, w):
            print(f"   eta={eta_s} m={m}: parameters differ from the family rule {fam}")
            failures += 1
            continue
        size_a, size_aa, nlb, n, h = exact_quantities(m, k, r, w)
        cond = 2 * w >= n - h and r + w <= m // 2
        lb = ratio_lower_bound(size_a, size_aa, nlb)
        ok = cond and lb >= claim and nlb >= 2 ** (n - h - 1)
        failures += not ok
        _, kk_hi = log2_interval(size_aa)
        a_lo, _ = log2_interval(size_a)
        print(f"   eta={eta_s:>5} m={m:>6} n={n:>6} log2K<={kk_hi - a_lo:9.3f} "
              f"log2N>={log2_interval(nlb)[0]:9.3f} ratio>={lb:.5f} "
              f"(file {float(claim):.4f}; limit {limit_ratio(float(eta_s)):.5f}) "
              f"{'OK' if ok else 'FAILED'}")

    print("3. limit c(eta) = 2 delta/(2 delta - g), delta = 1-H(1/2-eta), g = 1-H(1/2-eta+delta)")
    prev = 0
    for eta in (0.1, 0.05, 0.02, 0.01, 0.003, 0.001, 0.0003, 0.0001):
        c = limit_ratio(eta)
        print(f"   eta={eta:<7} c={c:.6f}   2/(1+5.771 eta)={2 / (1 + 4 / math.log(2) * eta):.6f}")
        failures += not (prev < c < 2)
        prev = c
    print("   c(eta) increases toward 2 as eta -> 0 (README gives the expansion)")

    print("4. controls and bad examples (each must come out as stated)")
    gt = gt2009_ball_ratio(0.0939288)
    print(f"   Green-Tao 2009 Hamming-ball exponent at alpha=0.0939288: {gt:.5f} (expect 1.46601)")
    failures += abs(gt - 1.46601) > 1e-5
    # a plain Hamming ball (k = 0) must stay below the 1.46601 exponent
    for m in (2000, 8000):
        r = round(0.0939288 * m)
        sa, saa, nlb, n, h = exact_quantities(m, 0, r, 0)
        lb = ratio_lower_bound(sa, saa, nlb)
        print(f"   Hamming ball alone, m={m}: ratio bound {lb:.5f} (must be < 1.46601)")
        failures += not lb < 1.46601
    # a claim above the true value must be rejected
    m, k, r, w = family(Fraction("0.05"), 8000)
    sa, saa, nlb, n, h = exact_quantities(m, k, r, w)
    lb = ratio_lower_bound(sa, saa, nlb)
    print(f"   claim ratio >= 2 at eta=0.05, m=8000 -> {'accepted (BAD)' if lb >= 2 else 'rejected: OK'}")
    failures += lb >= 2
    # too small a second radius destroys the gain
    sa, saa, nlb, n, h = exact_quantities(m, k, r, 1)
    lb = ratio_lower_bound(sa, saa, nlb)
    print(f"   same set with w=1 instead of w=k: ratio bound {lb:.5f} "
          f"({'drops below 1.46601: OK' if lb < 1.46601 else 'did not drop (BAD)'})")
    failures += not lb < 1.46601
    # a wrong |A+A| formula (B1+B2 term left out) must disagree with the file
    lines = [row for row in small if row[2] > row[3]]
    if lines:
        m, k, r, w, sa, saa, nlb = lines[0]
        vols = ball_volumes(m, [2 * r])
        wrong = vols[2 * r] + V(m, 2 * w) * (2 ** k - 1)
        print(f"   wrong |A+A| formula on the first small line with r > w: {wrong} vs file {saa} -> "
              f"{'rejected: OK' if wrong != saa else 'accepted (BAD)'}")
        failures += wrong == saa

    print("ALL CHECKS PASSED" if failures == 0 else f"{failures} CHECK(S) FAILED")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
