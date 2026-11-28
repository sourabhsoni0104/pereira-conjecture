# Resolving a little-known open conjecture: OEIS A224292

**Result:** a proof of the conjectured generating function for
[A224292](https://oeis.org/A224292), *the number of permutations of length n that avoid 1234
and contain exactly one occurrence of 1243*:

    G(x) = (1 - 10x + 29x^2 - 24x^3 + 4x^4 - (1 - 7x + 12x^2 - 4x^3) sqrt(1 - 6x + x^2)) / (8x^2)

The proof also gives the two D-finite recurrences and the asymptotic formula listed as
conjectures in the same entry. It also proves the entry's unproved remark that the same
numbers count permutations avoiding 1243 with exactly one 1234.

The full proof is in **[PROOF.md](PROOF.md)**, and as a typeset paper in
**[paper/a224292.pdf](paper/a224292.pdf)** (LaTeX source `paper/a224292.tex`).

## Why this problem

The task required a conjecture that is genuinely open, not a numeric or "n-th case"
instance, and preferably obscure. The g.f. conjecture here was posted to the OEIS on
2026-11-10, eighteen days before this work. The sequence dates from 2013 (B. Nakamura), who
computed terms and expected P-recursiveness but proved no formula. It is a statement
about an infinite family (all n), and it is obscure.

## How the proof goes (one paragraph)

Apply reverse-complement to turn the problem into "avoid 1234, exactly one 2134". Both
patterns now end in their largest letter. So when the maximum entry is inserted into a
permutation, the new occurrences it creates depend only on the prefix to its left: they
number #123 + #213 in that prefix, which is Σ C(λ_i, 2), where λ_i counts smaller entries
to the left of entry i. This gives a two-layer generating tree. Layer 0 is the classical
Schröder tree. One extra statistic u (how many slots create exactly one new occurrence)
and one bit ε = [π₁ > π₂] are enough to describe the transitions into layer 1. Two
applications of the kernel method, with the same kernel `1 − s − xs + 2xs²`, then give G(x).

## Work log

1. **Candidate search.** I searched the OEIS for conjectured formulas on combinatorial
   sequences (pattern-avoiding permutations, lattice paths, tilings).
2. **First candidate rejected:** A048285 (Dyck paths with nondecreasing peaks, Bala's 2017
   g.f.). I found a short proof, then found it already in Elizalde (arXiv:2008.05669,
   §4.2). Not open, so discarded. See PROOF.md §8.
3. **Chosen:** A224292. Brute force (`code/brute.py`) reproduced the data, n ≤ 9.
4. **First attempt** used the original patterns (1234, 1243) with insertion of the
   maximum. The transition statistic depended on suffix structure and got messy
   (`code/exploration/`).
5. **Key idea:** reverse-complement to (1234, 2134), where activity depends on prefixes
   only. I found the rules, then proved them (Lemmas 1–3) and checked every rule on every
   permutation up to n = 10 (`code/verify_rules.py`).
6. **Algebra:** kernel method, done exactly in `code/solve.py`. The difference from the
   conjectured g.f. simplifies to 0. The recurrences and asymptotic follow.
7. **Cross-checks:** the label-only tree matches the OEIS b-file for n = 1..44, for both
   the main count and the companion count (`code/tree.py`).
8. **Novelty check:** the OEIS entry, Nakamura's paper, and web searches. No prior proof
   found (PROOF.md §7).

## Reproducing

```sh
cd code
python3 brute.py 9            # direct enumeration, original patterns (1234, 1243)
python3 verify_rules.py 10    # checks every generating-tree rule, n <= 10  (~20 s)
python3 verify_rules.py 10 2  # same for the companion count (avoid 1243, one 1234)
python3 tree.py               # tree vs OEIS b-file, n <= 44
python3 solve.py              # needs sympy: kernel method + recurrences + asymptotics
cd ../paper && tectonic -X compile a224292.tex   # rebuild the PDF
```

## Caveats

The combinatorial lemmas are proved by hand in PROOF.md and checked exhaustively for
n ≤ 10. The algebra is exact computer algebra. The proof has not been independently
peer-reviewed. A careful reader should check Lemma 3 in particular, since all the label
rules come from it.
