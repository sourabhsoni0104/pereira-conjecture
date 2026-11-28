"""Run the (proved) generating tree on labels only, far beyond brute force,
and compare with the OEIS b-file of A224292 (n = 1..44)."""
from collections import Counter
import sys

def run(N, variant=1):
    L0 = Counter({(2, 0, 0): 1})          # n = 1: the permutation 1  (k=2, u=0)
    L1 = Counter()
    out = {1: (1, 0)}
    for n in range(1, N):
        A0, A1 = Counter(), Counter()
        for (k, u, e), c in L0.items():
            A0[(k+1, u, 1)] += c                       # q = 0
            A0[(k+1, u, 0)] += c                       # q = 1
            if k >= 3:                                 # q = 2 exists iff t >= 2
                f = e if variant == 1 else 1 - e
                A0[(3, f*(k-2), e)] += c
            for q in range(3, k):                      # q = 3..t
                A0[(q+1, 0, e)] += c
            if u: A1[k] += u*c                         # the u one-slots
        for k, c in L1.items():
            A1[k+1] += 2*c
            for q in range(2, k): A1[q+1] += c
        L0, L1 = A0, A1
        out[n+1] = (sum(L0.values()), sum(L1.values()))
    return out

if __name__ == "__main__":
    N = 44
    b = {int(a): int(v) for a, v in (l.split() for l in open('b224292.txt') if l.strip() and not l.startswith('#'))}
    for variant in (1, 2):
        out = run(N, variant)
        assert all(out[n][1] == b[n] for n in range(1, N+1)), variant
        print(f"variant {variant}: tree agrees with b-file for n=1..{N}; a(44) = {out[44][1]}")
    # layer 0 must be the large Schroeder numbers r_{n-1}
    r = [1, 2]
    for m in range(2, N):
        r.append(((6*m - 3)*r[-1] - (m - 2)*r[-2]) // (m + 1))
    assert all(run(N)[n][0] == r[n-1] for n in range(1, N+1))
    print("layer 0 = large Schroeder numbers, n=1..44")
