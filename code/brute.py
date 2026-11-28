"""Brute-force tools: permutations avoiding 1234 with at most one 1243.

Grows permutations by inserting the new maximum n+1 (both layers are closed
under deleting the maximum, since deleting an entry never creates occurrences).
"""
from itertools import combinations
import sys

def count_occ(p, pat):
    k = len(pat)
    c = 0
    for idx in combinations(range(len(p)), k):
        vals = [p[i] for i in idx]
        order = sorted(range(k), key=lambda t: vals[t])
        rank = [0]*k
        for r, t in enumerate(order):
            rank[t] = r + 1
        if tuple(rank) == pat:
            c += 1
    return c

def new_counts(p, s):
    """Inserting max at slot s (after first s entries): (#new 1234, #new 1243)."""
    pre, suf = p[:s], p[s:]
    n123 = 0
    for i in range(len(pre)):
        for j in range(i+1, len(pre)):
            if pre[i] < pre[j]:
                n123 += sum(1 for k in range(j+1, len(pre)) if pre[k] > pre[j])
    n1243 = 0
    for i in range(len(pre)):
        for j in range(i+1, len(pre)):
            if pre[i] < pre[j]:
                n1243 += sum(1 for x in suf if x > pre[j])
    return n123, n1243

def levels(N):
    L0 = {(): None}
    L1 = {}
    out = [(1, 0)]
    for n in range(N):
        A0, A1 = {}, {}
        for p in L0:
            for s in range(n+1):
                a, b = new_counts(p, s)
                q = p[:s] + (n+1,) + p[s:]
                if a == 0 and b == 0: A0[q] = None
                elif a == 0 and b == 1: A1[q] = None
        for p in L1:
            for s in range(n+1):
                a, b = new_counts(p, s)
                if a == 0 and b == 0:
                    A1[p[:s] + (n+1,) + p[s:]] = None
        L0, L1 = A0, A1
        out.append((len(L0), len(L1)))
        yield n+1, L0, L1

if __name__ == "__main__":
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 8
    for n, L0, L1 in levels(N):
        # sanity check against direct definition for small n
        if n <= 7:
            from itertools import permutations
            d0 = d1 = 0
            for p in permutations(range(1, n+1)):
                if count_occ(p, (1,2,3,4)) == 0:
                    c = count_occ(p, (1,2,4,3))
                    d0 += c == 0; d1 += c == 1
            assert (d0, d1) == (len(L0), len(L1)), (n, d0, d1, len(L0), len(L1))
        print(n, len(L0), len(L1))
