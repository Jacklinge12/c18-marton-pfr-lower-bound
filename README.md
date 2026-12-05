# C18, Marton's conjecture (PFR) constant in F_2^n: lower bound raised from 1.46601 to 2

> **Status (review of 5 Dec 2026, coordinating session):** proof read line by line and the closed forms re-checked with separate exact-integer code; a literature search (Dec 2026) found no lower bound above Green-Tao's 1.46601. Not yet submitted anywhere.

## The problem

From constants/18a.md of Terence Tao's optimization-constants list (github.com/teorth/optimizationproblems):

> C18 is the least constant such that, whenever A is a subset of F_2^n with |A+A| <= K|A|, then A can be
> covered by K^{C18+o(1)} cosets of a subspace of cardinality at most |A|, where o(1) is with respect to K -> infinity.

Write N(A) for the least number of cosets of one subspace H with |H| <= |A| that cover A, and K = |A+A|/|A|.
A lower bound C18 >= c means: there are sets with K -> infinity and log N(A) / log K -> c (or more).

## Previous best value

Lower bound **1.46601**, [GT2009] (B. Green, T. Tao, *Freiman's theorem in finite fields via extremal set theory*,
Combin. Probab. Comput. 18 (2009) 335-355, arXiv math/0703668, Theorems 1.8 and 1.10), from Hamming balls.
Upper bound 9 [L2024].

Checked on 2026-12-05 (19:52 UTC):

- teorth/optimizationproblems, branch main at commit 2a695eb (committed 2026-12-05 09:38 -0800),
  file constants/18a.md: lower bounds 1 (trivial) and 1.46601 [GT2009]. None of the 527 open or closed
  pull-request heads fetched at that time touches 18a.
- GT2009 itself: the lower bounds there are K^1.46601 << G_SMD(K) and K^1.46601 << G_D(K), both from a Hamming ball.
- T. Tao, blog post "An abridged proof of Marton's conjecture" (2024-06-22), Tao's own comment of
  2024-06-23: "By considering Hamming balls, it is known that the best constant C ... is at least 1.46601".
- B. Green, "100 open problems" (problem 49), B. Green's PFR notes, J. Briet's survey (NAW, Dec 2024):
  no lower bound for the exponent.
- Z. Song, S. Yue, arXiv 2608.30336 (Aug 2026), an upper-bound paper: its abstract (read through a third-party
  summary page; the arXiv page itself hit a fetch limit) gives no new lower bound. It reports an upper bound
  below 9, so the upper-bound row of 18a may also be out of date; that was not checked further.

## New value

**C18 >= 2.** More precisely, for every eta in (0, 1/8],

    C18 >= c(eta) = 2 delta / (2 delta - g),   delta = 1 - H(1/2 - eta),   g = 1 - H(1/2 - eta + delta),

with H the binary entropy, and c(eta) = 2 / (1 + (4/ln 2) eta + O(eta^2)) -> 2 as eta -> 0.
For example c(0.01) = 1.8924, c(0.001) = 1.98854, c(0.0001) = 1.99885.

The sets used are downsets, so the same argument raises GT2009's downset lower bound G_D(K) >> K^1.46601
to K^(2 - o(1)). (They are not shift-minimal in any coordinate order, so GT2009's G_SMD bound is untouched.)

## The construction

Split the coordinates as F_2^m x F_2^k (x = first m coordinates, y = last k). For 0 <= w <= r let

    B1 = {(x, 0) : |x| <= r}            (a Hamming ball of radius just under m/2, with y = 0)
    B2 = {(x, y) : |x| <= w, any y}     (a small ball times the whole y-cube)
    A  = B1 u B2.

The family: fix eta, take r = floor((1/2 - eta) m), and k = w = m - floor(log2 V(m, r)), where
V(s, a) = sum_{j <= a} binom(s, j). Then let m -> infinity.

Why it works: B1 + B1 fills almost all of F_2^m, so the ball alone already has doubling about 2^(delta m), but
B1 + B2 stays inside a ball of radius below m/2. The extra k ~ delta m coordinates multiply the covering number
by 2^k while the doubling grows only by 2^(k - g m), and g is close to delta.

## Proof

**Lemma 1 (coordinate bound).** Let A be a subset of F_2^n and H a subspace of dimension d. The number of cosets
of H that meet A is at least min over S, |S| = n - d, of |A n F_2^S|, where F_2^S is the set of vectors supported in S.

*Proof.* Let p: F_2^n -> F_2^n / H. The images p(e_1), ..., p(e_n) span the quotient, which has dimension n - d,
so some n - d of them, indexed by a set S, form a basis. Then p maps F_2^S bijectively onto the quotient, so the
elements of A n F_2^S lie in pairwise different cosets of H.

A smaller d only enlarges the sets S, so with h = floor(log2 |A|) (the largest allowed dimension)

    N(A) >= min over |S| = n - h of |A n F_2^S|.                                   (1)

**Lemma 2 (exact counts).** For w <= r:

    |A|   = V(m, r) + V(m, w) (2^k - 1)
    A + A = (ball_{r+w} x F_2^k)  u  (ball_{2r} x {0}),  so  |A+A| = V(m, r+w) 2^k + V(m, 2r) - V(m, r+w)
    |A n F_2^S| = V(s1, r) + V(s1, w) (2^{s2} - 1),  where s1, s2 = number of x- and y-coordinates in S

(radii capped at m). *Proof.* In F_2^m, ball_a + ball_b = ball_{a+b}: |x + x'| <= |x| + |x'|, and a vector of
weight <= a + b splits into two vectors of disjoint support with weights <= a and <= b. Hence B1 + B1 = ball_{2r} x {0},
B1 + B2 = ball_{r+w} x F_2^k, and B2 + B2 = ball_{2w} x F_2^k lies inside B1 + B2. The rest is counting
(the part of B2 with y = 0 lies in B1).

In particular, if 2w >= n - h then V(s1, w) >= 2^(s1 - 1) for every s1 <= n - h, and (1) gives

    N(A) >= 2^(n-h-1) >= 2^n / (2|A|).                                              (2)

**Theorem.** Fix eta in (0, 1/8] and use the family above. As m -> infinity, K -> infinity and
liminf log N(A) / log K >= c(eta). Hence C18 >= c(eta) for every such eta, and so C18 >= 2.

*Proof.* We use 2^(sH(a/s)) / (s+1) <= V(s, a) <= 2^(sH(a/s)) for 0 <= a <= s/2, and that H has bounded slope
on [1/4, 1/2], so a change of O(log m / m) in the argument changes m H(.) by O(log m). All O(.) are for fixed eta.

- Since H(p) >= 4p(1 - p), delta = 1 - H(1/2 - eta) <= 4 eta^2 <= eta / 2 (and delta <= 1/16).
- log2 V(m, r) = (1 - delta) m + O(log m), so k = w = delta m + O(log m).
- h = floor(log2 |A|) >= floor(log2 V(m, r)) = m - k, so n - h <= 2k = 2w and (2) applies:
  log2 N(A) >= n - log2 |A| - 1.
- |A| <= V(m, r) + V(m, k) 2^k, and log2(V(m, k) 2^k) <= (H(k/m) + k/m) m <= 0.41 m + o(m) < (1 - delta) m - Omega(m),
  so log2 |A| = (1 - delta) m + O(log m) and log2 N(A) >= 2 delta m - O(log m).
- r + w = (1/2 - eta + delta) m + O(log m) <= m/2 for large m. Since 1/2 - eta < 1/2 - eta + delta <= 1/2 and H is
  increasing there, 0 < g < delta. So V(m, r+w) 2^k = 2^((1 - g + delta) m + O(log m)), which exceeds 2^m >= V(m, 2r)
  by a factor 2^((delta - g) m - O(log m)). Hence log2 |A+A| = (1 - g + delta) m + O(log m).
- log2 K = log2 |A+A| - log2 |A| = (2 delta - g) m + O(log m), which tends to infinity because 2 delta - g > delta > 0.

So log N(A) / log K >= (2 delta m - O(log m)) / ((2 delta - g) m + O(log m)) -> 2 delta / (2 delta - g) = c(eta).
If C18 were smaller than c(eta), then N(A) <= K^(C18 + o(1)) would fail along this sequence.

*Limit.* delta = (2/ln 2) eta^2 + O(eta^4) and g = 1 - H(1/2 - (eta - delta)) = (2/ln 2)(eta - delta)^2 + O(eta^4)
= delta - (4/ln 2) eta delta + O(eta^4), so g/delta = 1 - (4/ln 2) eta + O(eta^2) and
c(eta) = 2 / (2 - g/delta) = 2 / (1 + (4/ln 2) eta + O(eta^2)) -> 2.

## How it was found

A computer search over unions of products of Hamming balls on two or three blocks of coordinates, scored with the
coordinate bound (1) and the exact sumset size. As a control, the same scoring reproduces GT2009's Hamming-ball
exponent 1.46601 exactly. The best structures found were always one ball of radius just under half plus a thin piece
that is full on a few extra coordinates; the closed form above came from that. With three blocks the optimizer found
no gain over two blocks at the same eta (about 1.90 for both at eta = 0.03). Whether some other shape beats 2 is open.

## Files

- `instances.txt`: the data file. `small m k r w |A| |A+A| B` lines are tiny instances (n <= 7) with the exact
  |A|, |A+A| and the coordinate bound B of (1). `large eta m k r w R` lines are members of the family with a
  rigorous lower bound R for log B / log K, computed with exact integers. Comments in the file explain the format.
- `verify.py` (program B): recomputes every line of `instances.txt` from the closed formulas of Lemma 2 with exact
  integers, checks the conditions 2w >= n - h and r + w <= m/2, prints rigorous lower bounds for log N / log K
  (for example at eta = 0.01, m = 128000, an explicit set with log2 K about 44.6 has log N / log K >= 1.8738),
  tabulates c(eta), and runs controls: GT2009's 1.46601 is reproduced, a plain Hamming ball stays below 1.46601,
  a false claim (ratio 2 at eta = 0.05) is rejected, a too-small w loses the gain, and a wrong sumset formula is
  caught.
- `brute_force.py` (program A, written separately and as simply as possible): builds the sets element by element,
  computes |A+A| by listing all sums and N(A) by listing every subspace of F_2^n of size <= |A|, straight from the
  definition. It checks Lemma 1 on 595 random sets and random downsets, checks every `small` line (all match, and the
  true N equals the bound on all of them), and must reject three bad examples: a wrong file line, a false version of
  Lemma 1 with |S| one too large (it is caught on 33 of 200 random sets), and a claim that a subspace needs 2 cosets.

Both programs use the Python standard library only.

## How to run

    python3 verify.py instances.txt        # about 10 seconds
    python3 brute_force.py instances.txt   # about 10 seconds

Each prints `ALL CHECKS PASSED` at the end and exits with status 0.

The theorem itself is the proof above; the programs check its ingredients (Lemma 1 and the formulas of Lemma 2 on
small cases from the definition, and the exact numbers along the family), not the limit.
