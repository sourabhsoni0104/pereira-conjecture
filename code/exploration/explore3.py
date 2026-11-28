import sys, os; sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from brute import levels, new_counts
from collections import Counter
def ninv(pre):
    return sum(1 for i in range(len(pre)) for j in range(i+1,len(pre)) if pre[i]<pre[j])
def lab(p):
    n=len(p)
    act=[s for s in range(n+1) if new_counts(p,s)==(0,0)]
    one=[s for s in range(n+1) if new_counts(p,s)==(0,1)]
    d=1
    while d<n and p[d]<p[d-1]: d+=1
    if n==0: d=0
    e=d
    while e<n and ninv(p[:e+1])==1: e+=1
    return len(act), d+1, len(one), e-d
C=Counter()
for n,L0,L1 in levels(8):
    for p in L0:
        k,j,u,r=lab(p)
        C[(u==r, u==0, r==0, k-j>=r, u<=r)]+=1
        if n==8 and u!=r and u!=0 and C['ex']<8:
            C['ex']+=1; print(p,(k,j,u,r))
print(C)
