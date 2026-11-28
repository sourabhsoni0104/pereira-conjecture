import sys, os; sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from brute import levels, new_counts
from collections import Counter
def stats(p):
    n=len(p)
    act=[s for s in range(n+1) if new_counts(p,s)==(0,0)]
    one=[s for s in range(n+1) if new_counts(p,s)==(0,1)]
    d=1
    while d<n and p[d]<p[d-1]: d+=1
    if n==0: d=0
    return act,one,d
bad=Counter(); shapes=Counter()
for n,L0,L1 in levels(8):
    for p in L0:
        act,one,d=stats(p)
        t=len(act)-1
        assert act==list(range(t+1)) and t>=d
        if one:
            # contiguous? starts at t+1?
            shapes[(one[0]==t+1, one==list(range(one[0],one[-1]+1)))]+=1
    for p in L1:
        act,one,d=stats(p)
        t=len(act)-1
        assert act==list(range(t+1)) and t>=d
print(shapes)
