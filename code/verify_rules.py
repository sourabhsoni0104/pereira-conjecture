"""Usage: python3 verify_rules.py N [variant]
variant 1 (default): L1 = Av(1234), exactly one 2134   (rc of A224292 definition)
variant 2:           L1 = Av(2134), exactly one 1234   (rc of the A224292 comment)

Exhaustively verify the generating-tree rules for
   L0 = Av(1234, 2134)   and   L1 = {Av(1234) with exactly one 2134}
(reverse-complement of the A224292 setting) for all n <= N.

Label of pi: k = t+1, where t = largest p with prefix pi[:p] in Av(123,213);
u = number of slots p whose prefix has (#123, #213) = (0, 1);
eps = [pi_1 > pi_2].
Claimed rules (insertion of the new maximum n+1 at slot q):
  L0 (k,u,eps):  q=0 -> L0 (k+1,u,1);  q=1 -> L0 (k+1,u,0);
                 q=2 -> L0 (3, eps*(k-2), eps);  3<=q<=k-1 -> L0 (q+1, 0, eps);
                 the u one-slots are exactly t+1..t+u, each -> L1 (k)
                 all other slots create a forbidden/second occurrence.
  L1 (k):        q=0,1 -> (k+1);  2<=q<=k-1 -> (q+1); all other slots die.
"""
import sys
from itertools import permutations, combinations

def occ(p, pat):
    k = len(pat); c = 0
    for idx in combinations(range(len(p)), k):
        v = [p[i] for i in idx]
        if all((v[a] < v[b]) == (pat[a] < pat[b]) for a in range(k) for b in range(a+1, k)):
            c += 1
    return c

def created(p, s):
    """(#new 1234, #new 2134) when the maximum is inserted at slot s:
    = (#123, #213) inside the prefix p[:s]."""
    pre = p[:s]; a = b = 0
    for x, y, z in combinations(pre, 3):
        if x < y < z: a += 1
        if y < x < z: b += 1
    return a, b

def label(p):
    n = len(p)
    act = [s for s in range(n+1) if created(p, s) == (0, 0)]
    one = [s for s in range(n+1) if created(p, s) == ONE]
    t = len(act) - 1
    assert act == list(range(t+1))
    assert one == list(range(t+1, t+1+len(one)))
    eps = int(n >= 2 and p[0] > p[1])
    return t+1, len(one), eps

def ins(p, q, m): return p[:q] + (m,) + p[q:]

N = int(sys.argv[1]) if len(sys.argv) > 1 else 9
V = int(sys.argv[2]) if len(sys.argv) > 2 else 1
ONE = (0, 1) if V == 1 else (1, 0)
L0, L1 = [(1,)], []
for n in range(1, N):
    NL0, NL1 = [], []
    for p in L0:
        k, u, e = label(p); t = k-1
        for q in range(n+1):
            c = ins(p, q, n+1); a, b = created(p, q)
            if q <= t:
                kk, uu, ee = label(c)
                if q == 0: exp = (k+1, u, 1)
                elif q == 1: exp = (k+1, u, 0)
                elif q == 2: exp = (3, (e if V == 1 else 1-e)*(k-2), e)
                else: exp = (q+1, 0, e)
                assert (kk, uu, ee) == exp, (p, q, (kk, uu, ee), exp)
                NL0.append(c)
            elif t < q <= t+u:
                assert (a, b) == ONE
                assert label(c)[0] == k
                NL1.append(c)
            else:
                assert (a, b) != (0, 0) and (a, b) != ONE
    for p in L1:
        k, _, _ = label(p); t = k-1
        for q in range(n+1):
            c = ins(p, q, n+1)
            if q <= t:
                exp = k+1 if q <= 1 else q+1
                assert label(c)[0] == exp
                NL1.append(c)
            else:
                assert created(p, q) != (0, 0)
    L0, L1 = NL0, NL1
    m = n+1
    if m <= 8:   # compare with the definition directly
        D0 = sum(1 for p in permutations(range(1, m+1)) if occ(p,(1,2,3,4))==0 and occ(p,(2,1,3,4))==0)
        D1 = sum(1 for p in permutations(range(1, m+1)) if occ(p,(1,2,3,4))==0 and occ(p,(2,1,3,4))==1) if V == 1 else \
             sum(1 for p in permutations(range(1, m+1)) if occ(p,(1,2,3,4))==1 and occ(p,(2,1,3,4))==0)
        assert (D0, D1) == (len(L0), len(L1))
        assert len(set(L0)) == len(L0) and len(set(L1)) == len(L1)
    print(m, len(L0), len(L1), "rules OK")
