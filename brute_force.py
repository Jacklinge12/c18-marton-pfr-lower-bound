#!/usr/bin/env python3
"""Program A: brute-force check straight from the definition (standard library only).

Vectors of F_2^n are Python ints (bit i = coordinate i).  For a set A this program
  * computes |A| and |A+A| by listing every sum a+b,
  * computes the covering number
        N(A) = min over all linear subspaces H with |H| <= |A|
               of the number of cosets of H that meet A,
    by listing every subspace H of F_2^n (no shortcuts),
  * computes the "coordinate bound" min over coordinate sets S, |S| = n - h,
    of |{a in A : supp(a) inside S}|, by listing every S.

It checks:
  1. the coordinate bound never exceeds N(A) (random sets and all instances);
  2. every small instance in instances.txt: |A|, |A+A| and the coordinate bound
     equal the numbers written in the file, and N(A) >= the bound;
  3. bad examples: it must reject a false file line and a false covering claim.

Run:  python3 brute_force.py [instances.txt]
"""
import itertools
import random
import sys


def popcount(x):
    return bin(x).count("1")


def all_subspaces(n, maxdim):
    """Every linear subspace of F_2^n of dimension <= maxdim, as frozensets."""
    return [H for d in range(maxdim + 1) for H in subspaces_of_dim(n, d)]


_LEVELS = {}


def subspaces_of_dim(n, d):
    """All d-dimensional subspaces of F_2^n: grow each (d-1)-dim one by every vector outside it."""
    levels = _LEVELS.setdefault(n, [{frozenset([0])}])
    while len(levels) <= d:
        nxt = set()
        for H in levels[-1]:
            for v in range(1, 2 ** n):
                if v not in H:
                    nxt.add(frozenset(H | {h ^ v for h in H}))
        levels.append(nxt)
    return levels[d]


def subspaces(n, maxdim):
    return all_subspaces(n, maxdim)


def sumset(A):
    return {a ^ b for a in A for b in A}


def covering_number(A, n):
    """Least number of cosets of a subspace H with |H| <= |A| covering A."""
    maxdim = len(A).bit_length() - 1  # largest d with 2^d <= |A|
    best = None
    for H in subspaces(n, maxdim):
        assert len(H) <= len(A)
        cosets = {min(a ^ h for h in H) for a in A}
        if best is None or len(cosets) < best:
            best = len(cosets)
    return best


def coordinate_bound(A, n):
    h = len(A).bit_length() - 1
    best = None
    for S in itertools.combinations(range(n), n - h):
        mask = sum(1 << i for i in S)
        cnt = sum(1 for a in A if a & ~mask == 0)
        if best is None or cnt < best:
            best = cnt
    return best


def build_union(m, k, r, w):
    """A = {(x,0): |x|<=r}  union  {(x,y): |x|<=w, y any}.  x = low m bits, y = next k bits."""
    A = set()
    for x in range(2 ** m):
        if popcount(x) <= r:
            A.add(x)
        if popcount(x) <= w:
            for y in range(2 ** k):
                A.add(x | (y << m))
    return A


def read_small_instances(path):
    rows = []
    with open(path) as f:
        for line in f:
            line = line.split("#", 1)[0].split()
            if not line or line[0] != "small":
                continue
            m, k, r, w, sizeA, sizeAA, nlb = map(int, line[1:8])
            rows.append((m, k, r, w, sizeA, sizeAA, nlb))
    return rows


def check_instance(m, k, r, w, sizeA, sizeAA, nlb):
    n = m + k
    A = build_union(m, k, r, w)
    got = (len(A), len(sumset(A)), coordinate_bound(A, n))
    ok_file = got == (sizeA, sizeAA, nlb)
    N = covering_number(A, n)
    ok_cover = N >= nlb
    return ok_file and ok_cover, got, N


def main():
    path = sys.argv[1] if len(sys.argv) > 1 else "instances.txt"
    failures = 0

    # 0. the subspace lists are complete: their sizes match the Gaussian binomial counts
    for n in (4, 5, 6):
        for d in range(n + 1):
            num = den = 1
            for i in range(d):
                num *= 2 ** (n - i) - 1
                den *= 2 ** (i + 1) - 1
            if len(subspaces_of_dim(n, d)) != num // den:
                print("SUBSPACE COUNT WRONG", n, d)
                failures += 1
    print("subspace lists complete for n = 4, 5, 6 (Gaussian binomial counts):",
          "OK" if failures == 0 else "FAILED")

    # 1. coordinate bound <= true covering number, on random sets
    rng = random.Random(20261205)
    tested = 0
    for n, trials in ((4, 300), (5, 150), (6, 25)):
        for _ in range(trials):
            size = rng.randint(1, 2 ** (n - 1))
            A = set(rng.sample(range(2 ** n), size))
            if coordinate_bound(A, n) > covering_number(A, n):
                print("LEMMA FAILS on", n, sorted(A))
                failures += 1
            tested += 1
    # and on random downsets (closed under clearing bits)
    for n, trials in ((5, 100), (6, 20)):
        for _ in range(trials):
            gens = rng.sample(range(2 ** n), rng.randint(1, 4))
            A = {x for x in range(2 ** n) if any(x & ~g == 0 for g in gens)}
            if coordinate_bound(A, n) > covering_number(A, n):
                print("LEMMA FAILS on downset", n, sorted(A))
                failures += 1
            tested += 1
    print(f"coordinate bound <= covering number on {tested} random sets: "
          f"{'OK' if failures == 0 else 'FAILED'}")

    # 2. small instances from the data file
    rows = read_small_instances(path)
    for row in rows:
        ok, got, N = check_instance(*row)
        m, k, r, w = row[:4]
        print(f"m={m} k={k} r={r} w={w}: |A|={got[0]} |A+A|={got[1]} bound={got[2]} "
              f"true N={N}  {'OK' if ok else 'MISMATCH with file ' + str(row[4:])}")
        if not ok:
            failures += 1

    # 3. bad examples: the checks must be able to fail
    #    (a) a wrong file line (|A+A| one too small) must be rejected
    if rows:
        m, k, r, w, sA, sAA, nlb = rows[0]
        ok, _, _ = check_instance(m, k, r, w, sA, sAA - 1, nlb)
        print("bad example: wrong |A+A| in a file line ->", "accepted (BAD)" if ok else "rejected: OK")
        failures += ok
    #    (b) a false "lemma" (sets S one coordinate too large) must be caught by the random test
    caught = 0
    rng = random.Random(7)
    for _ in range(200):
        n = 5
        A = set(rng.sample(range(2 ** n), rng.randint(2, 16)))
        h = len(A).bit_length() - 1
        wrong = min(sum(1 for a in A if a & ~sum(1 << i for i in S) == 0)
                    for S in itertools.combinations(range(n), min(n, n - h + 1)))
        if wrong > covering_number(A, n):
            caught += 1
    print(f"bad example: a false bound (|S| = n-h+1) exceeds the true covering number "
          f"on {caught} of 200 random sets ->", "caught: OK" if caught else "NOT caught (BAD)")
    failures += caught == 0
    #    (c) a subspace needs exactly one coset, so a claim of 2 must be rejected
    sub = frozenset(range(8))  # span of e0, e1, e2 in F_2^6
    N = covering_number(sub, 6)
    print("bad example: claim 'a 3-dim subspace needs >= 2 cosets' ->",
          "rejected: OK" if N < 2 else "accepted (BAD)")
    failures += N >= 2

    print("ALL CHECKS PASSED" if failures == 0 else f"{failures} CHECK(S) FAILED")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
