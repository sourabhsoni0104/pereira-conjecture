import sys, os; sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from brute import levels, new_counts
from collections import defaultdict
def lab(p):
    n=len(p)
    act=[s for s in range(n+1) if new_counts(p,s)==(0,0)]
    one=[s for s in range(n+1) if new_counts(p,s)==(0,1)]
    d=1
    while d<n and p[d]<p[d-1]: d+=1
    if n==0: d=0
    return len(act), d+1, len(one)   # k, j, u
rules=defaultdict(set)
for n,L0,L1 in levels(8):
    for p in L0:
        k,j,u=lab(p)
        t=k-1; d=j-1
        for q in range(t+1):
            c=p[:q]+(n+1,)+p[q:]
            kind = 'q0' if q==0 else ('q<=d' if q<=d else 'q>d')
            rules[(kind,)].add(((k,j,u),q,lab(c)))
# try to express u' as function
from collections import Counter
for kind in ['q0','q<=d','q>d']:
    C=Counter()
    for (k,j,u),q,(k2,j2,u2) in rules[(kind,)]:
        C[(u2-u, u2-(k-j), u2==0)]+=1
    print(kind, sorted(C.items())[:30])
