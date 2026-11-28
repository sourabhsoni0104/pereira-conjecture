# Proof of the conjectured generating function of OEIS A224292

**Sequence.** OEIS [A224292](https://oeis.org/A224292): *a(n) = number of permutations of
length n that avoid 1234 and contain exactly one occurrence of 1243*
(1, 10, 71, 444, 2617, 14958, … for n = 4, 5, 6, …). Created by B. Nakamura (2013), who
computed terms via functional equations (arXiv:1301.5080) and expected them to be
P-recursive, but gave no formula.

**Conjectures stated in the entry (status on 2026-11-28: listed as conjectures, no proof known).**

| # | Conjecture | Author, date |
|---|---|---|
| C1 | G.f. `(1 - 10x + 29x^2 - 24x^3 + 4x^4 - (1 - 7x + 12x^2 - 4x^3) sqrt(1 - 6x + x^2)) / (8x^2)` | P. F. Pereira, Nov 10 2026 |
| C2 | `3(n+2)(n-4)a(n) - (17n^2-58n+75)a(n-1) - 3(n^2-8n+18)a(n-2) + (n-3)(n-5)a(n-3) = 0` | P. F. Pereira, Nov 08 2026 |
| C3 | `(n-4)(n+2)(14n-37)a(n) = 6(14n^3-86n^2+185n-140)a(n-1) - (n-4)(n-2)(14n-23)a(n-2)`, n ≥ 3 | V. Kotesovec, Nov 10 2026 |
| C4 | `a(n) ~ (3 - sqrt 2)(1 + sqrt 2)^(2n-1) / (sqrt(pi) 2^(5/4) n^(3/2))` | V. Kotesovec, Nov 10 2026 |

The entry also says, without proof, that a(n) **also counts permutations avoiding 1243
with exactly one occurrence of 1234** (call this C5).

## Main Theorem

Let `G(x) = sum_{n>=1} a(n) x^n`, and write `R = sqrt(1 - 6x + x^2)`. Then

    G(x) = (1 - 10x + 29x^2 - 24x^3 + 4x^4 - (1 - 7x + 12x^2 - 4x^3) R) / (8x^2).

Consequently C1–C4 hold, and so does C5: the number of permutations of length n that
avoid 1243 and contain exactly one 1234 has the same generating function.

The proof is a generating tree (insertion of the maximum entry) with two layers, followed
by the kernel method. Every combinatorial lemma below was also checked exhaustively by
computer for all permutations of length ≤ 10 (`code/verify_rules.py`). The algebra is done
in exact symbolic arithmetic (`code/solve.py`).

---

## 1. Reduction by symmetry

The reverse-complement map `rc(σ)_i = n + 1 - σ_{n+1-i}` is a bijection of `S_n`, and it
maps occurrences of a pattern τ bijectively to occurrences of `rc(τ)`. We have
`rc(1234) = 1234` and `rc(1243) = 2134`. Hence

* a(n) = #{σ ∈ S_n : σ avoids 1234 and has exactly one occurrence of 2134};
* the count in C5 = #{σ ∈ S_n : σ avoids 2134 and has exactly one occurrence of 1234}.

From now on we work with the patterns 1234 and 2134. The advantage is that both patterns
end with their largest letter.

## 2. Notation

For a word `w = w_1 … w_m` of distinct integers, let

    λ_w(i) = #{h < i : w_h < w_i}      (the number of smaller entries to the left of w_i).

An occurrence of 123 or 213 is a triple `h < h' < i` with `w_h, w_{h'} < w_i`. The pattern
is 123 when `w_h < w_{h'}` and 213 when `w_h > w_{h'}`. Therefore

    #123(w) + #213(w) = Σ_i  C(λ_w(i), 2).                                  (2.1)

Call `w` **good** if `λ_w(i) ≤ 1` for all i, i.e. `w` avoids both 123 and 213. Note that
`λ_w(i)` depends only on `w_1 … w_i`, and that `λ_w(1) = 0`, `λ_w(2) ≤ 1`.

For `π ∈ S_n` and a *slot* `q ∈ {0, …, n}`, let

    π^(q) = π_1 … π_q (n+1) π_{q+1} … π_n  ∈ S_{n+1}

be the result of inserting a new maximum after the first q entries. Every `σ ∈ S_{n+1}`
equals `π^(q)` for exactly one pair (π, q): delete the entry n+1.

**Lemma 1 (insertion of the maximum).** For every π and q,

    occ_1234(π^(q)) = occ_1234(π) + #123(π_1…π_q),
    occ_2134(π^(q)) = occ_2134(π) + #213(π_1…π_q).

*Proof.* Occurrences that avoid the entry n+1 are exactly the occurrences in π. In an
occurrence that uses n+1, that entry is the largest, so it must play the letter 4. Since 4
is the last letter of both 1234 and 2134, the other three entries lie in `π_1 … π_q` and
form a 123 or a 213, respectively. ∎

Define the two layers

    L0_n = {π ∈ S_n : occ_1234(π) = 0, occ_2134(π) = 0}     (this is Av_n(1234, 2134)),
    L1_n = {π ∈ S_n : occ_1234(π) = 0, occ_2134(π) = 1}.

Occurrence counts never decrease under insertion of the maximum. So by Lemma 1, with
`(α, β) = (#123, #213)(π_1 … π_q)`:

* `π^(q) ∈ L0`  ⇔  π ∈ L0 and (α, β) = (0, 0);
* `π^(q) ∈ L1`  ⇔  [π ∈ L1 and (α, β) = (0, 0)]  or  [π ∈ L0 and (α, β) = (0, 1)].   (2.2)

## 3. Statistics and the generating tree

For `π ∈ S_n` (n ≥ 1) define:

* `t(π)` = the largest p such that the prefix `π_1 … π_p` is good. Being good is closed
  under taking prefixes, so the prefixes of length 0, 1, …, t are good and the longer
  ones are not. Also `t ≥ min(n, 2)`. Put `k(π) = t(π) + 1` (the number of **active
  slots**). If `t < n`, then `π_{t+1}` is the first entry with `λ ≥ 2`.
* `O(π)` = the set of slots p with `(#123, #213)(π_1 … π_p) = (0, 1)` (**one-slots**).
* `ε(π) = [π_1 > π_2]` for n ≥ 2.

**Lemma 2 (shape of O(π)).** `O(π) = {t+1, t+2, …, t+u}` for some `u = u(π) ≥ 0`. More
precisely, u ≥ 1 iff `t < n`, `λ(t+1) = 2`, and the two smaller entries to the left of
`π_{t+1}` occur in decreasing order. In that case
`u = 1 + #{consecutive entries π_{t+2}, π_{t+3}, … with λ ≤ 1, up to the next entry with λ ≥ 2 or the end of π}`.

*Proof.* By (2.1), `(#123, #213)(π_1…π_p) = (0, 1)` means the following. Exactly one index
`i ≤ p` has `λ(i) = 2`, every other index has `λ ≤ 1`, and the two smaller entries to the
left of `π_i` form a 21, so the triple is a 213. Such a prefix is not good, so `p > t`.
Its unique index with `λ ≥ 2` must be the first such index of π, namely `i = t + 1`. The
characterisation follows, and the admissible p form an interval starting at t + 1. ∎

**Lemma 3 (labels of the children).** Let `π ∈ S_n`, n ≥ 1, with `t = t(π)`, `u = u(π)`,
and let `σ = π^(q)`. In σ, each old entry `π_j` keeps its λ-value, because the entry n+1
is larger and is never counted. The new entry n+1 gets `λ_σ = q`.

1. **q ∈ {0, 1}:** `t(σ) = t + 1`, `u(σ) = u`, and `ε(σ) = 1` if q = 0, `ε(σ) = 0` if q = 1.
2. **2 ≤ q ≤ t:** `t(σ) = q` and `ε(σ) = ε(π)`. Moreover `u(σ) = t − 1` if q = 2 and
   `ε(π) = 1`; otherwise `u(σ) = 0`.
3. **q ∈ O(π)** (so q ≥ t + 1): `t(σ) = t`.

*Proof.* The λ-sequence of σ is that of π with the value q inserted at position q + 1.

(1) The inserted value is ≤ 1. So the first entry with λ ≥ 2 is still `π_{t+1}`, now at
position t + 2, or there is none if t = n. Hence `t(σ) = t + 1`. Its two smaller left
neighbours are the same entries in the same order, and the entries after it are unchanged
with unchanged λ. Since `q ≤ 1 ≤ t`, the entry n+1 sits before `π_{t+1}`. By Lemma 2,
`u(σ) = u`. The first two entries of σ are `(n+1) π_1` or `π_1 (n+1)`, which gives ε.

(2) The entries `π_1, …, π_q` before n+1 have λ ≤ 1 because q ≤ t, and n+1 has λ = q ≥ 2.
So n+1, at position q + 1, is the first entry of σ with λ ≥ 2, and `t(σ) = q`. If q ≥ 3,
then λ(n+1) ≥ 3, and by Lemma 2 `u(σ) = 0`. If q = 2, the two smaller entries to the left
of n+1 are `π_1, π_2`. By Lemma 2, `u(σ) ≥ 1` iff `π_1 > π_2`. In that case the entries
following n+1 are `π_3, …, π_t` (all with λ ≤ 1), then `π_{t+1}` (λ ≥ 2), if it exists. So
`u(σ) = 1 + (t − 2) = t − 1`. The first two entries are unchanged because q ≥ 2.

(3) The entries `π_1, …, π_{t+1}` are unchanged and come before n+1, and `λ(π_{t+1}) ≥ 2`.
So `t(σ) = t`. ∎

**The generating tree.** Combine (2.2) with Lemmas 2 and 3. The allowed slots of a node
are its active slots `0 … t`. For a node of L0 they lead to L0, and the u one-slots
`t+1 … t+u` lead to L1. For a node of L1 the active slots lead to L1.

    L0 node (k, u, ε)  →  L0: (k+1, u, 1)  [q=0],   (k+1, u, 0)  [q=1],
                              (3, ε·(k−2), ε)  [q=2],   (m, 0, ε) for m = 4, …, k  [q = 3 … t],
                          L1: u children, each with label (k).
    L1 node (k)        →  L1: (k+1), (k+1), (3), (4), …, (k).

Root: n = 1, π = 1, with k = 2, u = 0. Its children are 21, with label (3, 0, 1), and 12,
with label (3, 0, 0). For n ≥ 2, `t ≥ 2`, so the q = 2 child exists. Dropping u and ε,
the L0 rule is the classical Schröder tree `(k) → (k+1)(k+1)(3)…(k)`, consistent with
the known fact that `|L0_n|` is the large Schröder number `r_{n−1}`.

## 4. Generating functions

All series lie in `Q[s, v][[x]]`: the coefficient of `x^n` is a polynomial. For ε ∈ {0, 1} let

    A_ε(s, v) = Σ_{n≥2} Σ_{π ∈ L0_n, ε(π)=ε} x^n s^{k(π)} v^{u(π)},     A = A_0 + A_1,
    B(s) = A(s, 1),   P(s) = A_1(s, 1),
    H(s)  = Σ_{n≥1} Σ_{π ∈ L1_n} x^n s^{k(π)},       so G(x) = H(1).

We use `Σ_{m=a}^{k} s^m = (s^a − s^{k+1})/(1 − s)`. Lemma 3 translates into:

    A_1(s,v) = x²s³ + xs·A(s,v) + xs³ v^{−2} A_1(v,1) + x(s⁴A_1(1,1) − sA_1(s,1))/(1−s)
    A_0(s,v) = x²s³ + xs·A(s,v) + xs³ A_0(1,1)        + x(s⁴A_0(1,1) − sA_0(s,1))/(1−s)
    H(s)     = x·∂_vA(s,v)|_{v=1} + 2xs·H(s) + x(s³H(1) − sH(s))/(1−s).

The term `xs³ v^{−2} A_1(v,1)` collects the q = 2 children of ε = 1 parents. Each has
s-degree 3 and u = k − 2, and every parent has k ≥ 3, so this is a genuine power series.

**(a) Schröder part.** Add the two equations at v = 1 and multiply by (1 − s):

    B(s)·K(s) = 2x²s³(1 − s) + xs³·B(1),        K(s) = 1 − s − xs + 2xs².

`K` has the root `s_0 = (1 + x − R)/(4x) = 1 + x + 3x² + 11x³ + … ∈ Q[[x]]`. Substituting
a power series with constant term 1 for s is a well-defined ring homomorphism
`Q[s][[x]] → Q[[x]]`, because the n-th term still has x-order ≥ n. So
`0 = 2x²s_0³(1 − s_0) + xs_0³B(1)`, which gives

    B(1) = −2x(1 − s_0) = (1 − 3x − R)/2 = 2x² + 6x³ + 22x⁴ + 90x⁵ + …   (Schröder, as expected).

**(b) A_0 and A_1 agree at v = 1.** At v = 1 the two equations for `A_0(s,1)` and
`A_1(s,1)` are the same equation `Y = x²s³ + xsB(s) + xs³Y(1) + x(s⁴Y(1) − sY(s))/(1 − s)`.
Its right-hand side determines the `x^n`-coefficient of Y from lower coefficients, so it
has a unique solution. Hence `A_0(s,1) = A_1(s,1)`, i.e. `P(s) = B(s)/2`. (`solve.py` also
solves for P(1) independently through the kernel root `s = 1/(1 − x)` and finds
`P(1) − B(1)/2 = 0`.)

**(c) The u-weight.** Let `D(s) = ∂_v A(s,v)|_{v=1}`. Differentiate both equations in v at
v = 1. Only the q = 0, 1 terms and the q = 2 term of the ε = 1 equation depend on v:

    D(s) = 2xs·D(s) + xs³·c,   c := P'(1) − 2P(1) = Σ_{π∈L0, ε(π)=1} (k(π) − 2) x^n,

so `D(s) = xs³c/(1 − 2xs)`. By (b), `c = B'(1)/2 − B(1)`. Differentiate (a) in s and set
s = 1:

    c = (1 − 5x + 2x² − (1 − 2x)R)/(4x) = x² + 5x³ + 23x⁴ + 107x⁵ + …

**(d) Layer 1.** Multiply the H-equation by (1 − s):

    H(s)·K(s) = (1 − s)·x²s³c/(1 − 2xs) + xs³·H(1).

This is the same kernel K. Substituting `s = s_0` gives

    G(x) = H(1) = −x(1 − s_0)·c / (1 − 2x s_0).

Simplifying this exactly (`code/solve.py`) gives

    G(x) = (1 − 10x + 29x² − 24x³ + 4x⁴ − (1 − 7x + 12x² − 4x³)R)/(8x²)
         = x⁴ + 10x⁵ + 71x⁶ + 444x⁷ + 2617x⁸ + 14958x⁹ + …,

which is exactly conjecture C1. ∎ (Main Theorem, C1)

## 5. Consequences

**C2, C3 (recurrences).** For a recurrence `Σ_i p_i(n) a(n−i) = 0`, set
`L = Σ_i x^i p_i(θ + i)` with `θ = x d/dx`. Then `[x^n] L G = Σ_i p_i(n) a(n−i)`, with
`a(m) = 0` for `m ≤ 0`. Applying both operators to the closed form of G gives `L G = 0`
identically (`solve.py`, exact computation). So both recurrences hold for every n, in
particular in the stated ranges.

**C4 (asymptotics).** `1 − 6x + x² = (1 − x/ρ)(1 − ρx)` with `ρ = 3 − 2√2 = (1 + √2)^{−2}`.
G is analytic in a Δ-domain at ρ: its only finite singularities are ρ and 1/ρ, and x = 0
is removable because G is a power series. Near ρ,
`G = (analytic) − Q(x)·√(1 − ρx)·√(1 − x/ρ)/(8x²)` with `Q = 1 − 7x + 12x² − 4x³`. The
Flajolet–Odlyzko transfer theorem gives `[x^n]√(1 − x/ρ) ~ −ρ^{−n}n^{−3/2}/(2√π)`, so

    a(n) ~ [Q(ρ)√(1 − ρ²)/(8ρ²)]·ρ^{−n}/(2√π n^{3/2}).

The constant equals `(3 − √2)/((1 + √2)√π·2^{5/4}) = 0.15581403810884196904…` (checked
symbolically). This is C4.

**C5 (the companion count).** For "avoid 2134, exactly one 1234" (the rc-image of C5),
Lemma 1 and (2.2) hold with the roles of 123 and 213 exchanged in the one-slot condition:
one-slots are now prefixes with `(#123, #213) = (1, 0)`. Lemma 2 holds with "decreasing"
replaced by "increasing". Lemma 3 holds with the q = 2 rule `u(σ) = t − 1` iff
`ε(π) = 0`. So in §4 the u-weight constant becomes
`c' = A_0'(1,1) − 2A_0(1,1) = B'(1)/2 − B(1) = c`, by (b). Everything else is identical,
so the generating function is the same G(x). (Checked: `verify_rules.py 10 2`, and
`tree.py` for n ≤ 44.) ∎

## 6. Verification summary

| Check | Range | Script |
|---|---|---|
| Lemmas 2–3 (every label rule, for every permutation of L0 and L1) | n ≤ 10 (206,098 + 84,063 perms at n=10) | `verify_rules.py 10`, `verify_rules.py 10 2` |
| Layers vs. direct pattern counting over all of S_n | n ≤ 8 | `verify_rules.py`, `brute.py` |
| Generating tree vs. OEIS b-file (both C1 and C5 counts) | n ≤ 44 | `tree.py` |
| Kernel-method solution equals the conjectured g.f. (difference = 0) | exact | `solve.py` |
| Recurrences C2, C3: operator applied to G is 0 | exact | `solve.py` |
| Asymptotic constant C4 | exact | `solve.py` |

## 7. Novelty check (done 2026-11-28)

* The OEIS entry (revision 25, last edited 2026-11-10) lists C1–C4 as conjectures. Its
  only reference is Nakamura's 2013 paper.
* Nakamura's paper (arXiv:1301.5080, §5) only computes terms. It says the sequences
  `c_{r,s}(n)` for r, s ≤ 1 are "almost certainly" P-recursive, but proves no formula.
* Web searches for proofs ("1234 avoiding exactly one 1243", "A224292", the
  reverse-complement form "exactly one 2134") found only work on the related avoidance
  classes, for example Callan on {1243, 2134}, A164651. None of it proves this result.

## 8. Side finding

OEIS A048285 (Dyck paths with nondecreasing peaks) still lists P. Bala's 2017 g.f. as
"conjectural". It is in fact proved in S. Elizalde, *Symmetric peaks and symmetric
valleys in Dyck paths* (arXiv:2008.05669, §4.2, formula for `M^≤(z)`), so it was not
used here. The OEIS entry could be annotated.
