"""Exact stress tests for CGA-001-12. Pure Python. No project imports."""
from fractions import Fraction as R
from math import isqrt
from random import Random

def literal(n):
    a=list(range(1,n+1))
    m=2
    while m<=len(a):
        del a[m-1::m]
        m+=1
    return len(a)

def discrepancy(xs):
    # For every contiguous sublist use max minus min of the empirical
    # CDF error on the circle, including the two sides of each jump.
    result=0
    for a in range(len(xs)):
        for b in range(a+1,len(xs)+1):
            pre=[i-(b-a)*t for i,t in enumerate(sorted(x%1 for x in xs[a:b]))]
            result=max(result,1+max(pre)-min(pre))
    return result

def run(n,deep):
    # Compute threshold crossings from forward counts, scanning backward.
    M=isqrt(n)
    counts=[n]
    q=[0]
    while True:
        j=counts[-1]//(len(counts)+1)
        if not j: break
        counts.append(counts[-1]-j)
        q.append(j)
    if n<=1024: assert counts[-1]==literal(n)
    v=len(counts)-1
    w=[None]
    p=[None,1]
    skips=ties=0
    for j in range(1,M+1):
        while v and q[v]<j: v-=1
        skips+=v==0 or q[v]>j
        z=R(j*v+counts[v],2*j)
        assert v<=z<v+1
        ties+=z==v
        w.append(z)
        if j>1:
            p.append(p[-1]*R(2*j-1,2*j-2))
            assert p[j-1]*(w[j-1]+R(1,2))-p[j]*(z+R(1,2)) == p[j-1]*(z-v-R(1,2))/(2*j-2)
    assert abs(counts[-1]-w[1]-R(1,2))<=R(1,2)
    tests=0
    if deep:
        # Include blocks crossing ties and skipped quotients. Check both
        # conditional endpoints and exact supremum over all circular arcs.
        for J in [2,4,8,16,32,64]:
            for a in range(J,min(2*J,M+1),min(J//2,8)):
                b=min(a+min(J//2,8)-1,2*J-1,M)
                actual=w[a:b+1]
                smooth=[p[b]*(w[b]+R(1,2))/p[i]-R(1,2) for i in range(a,b+1)]
                dw=discrepancy(actual)
                df=discrepancy(smooth)
                assert all(2*i*abs(w[i]-smooth[i-a])<=dw for i in range(a,b+1))
                assert (J-(b-a+1))*dw<=J*df
                tests+=1
    return M,skips,ties,tests

if __name__=="__main__":
    rng=Random(17008)
    cases=set(range(1,1025))
    for k in range(33,130,4):
        cases.update((k*k-1,k*k,k*k+1))
    cases.update(rng.randrange(1025,11000) for _ in range(50))
    checks=[run(n,n%16==0 or n>1024) for n in sorted(cases)]
    print("windows, thresholds, skipped, integer crossings, exact discrepancy blocks")
    print(len(checks),*map(sum,zip(*checks)))
