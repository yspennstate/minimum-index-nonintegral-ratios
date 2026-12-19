"""Checks for the rare-long-path estimate, offline with the standard library.

Place next to ratio_scale.py and run with assertions enabled. These
are finite checks on the comparisons.
"""
from decimal import Decimal as D
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from collections import Counter
import time
from ratio_scale import solve, pars, num, root

def above_tree(inv, leaves, E):
    # Positive definiteness of the pinned tree Laplacian minus I/inv.
    # Equal subtrees share a calculation, without becoming one vertex.
    level=D(1)/inv
    @lru_cache(None)
    def eliminate(l):
        if l==1:return 1-level
        l0=l//2
        left,right=eliminate(l0),eliminate(l-l0)
        if min(left,right)<=0:return D(-1)
        return 3-level-1/left-1/right
    return eliminate(leaves)+E-1>0

def levels(h, theta, E, W):
    t=num(theta)
    m=1/t
    r=2**h
    last=m-(r-1)
    p=min(D(3),D(r)/last)
    # Inverse Rayleigh quotient of the constant function, by cuts.
    avg=m/E+sum((m-(2**i-1))**2/2**i for i in range(1,h))/m+last/(p*m)
    inv=1/W
    assert inv-avg > -D('1e-12')
    main=m/E+m-2*h
    assert abs(inv-main)<10
    assert abs(avg-main)<10
    return main,inv,avg

def compare():
    then=time.monotonic()
    stats=Counter()
    limits=[]
    examples=[]
    for h,frac,a in product((2,3,4,7,10,16,23,32,48),
                       (F(1,10**5),F(1,7),F(1,6),F(1,3),F(2,5),F(1,2),F(3,4),F(1)),
                       (1,2,5,16,128,10000)):
        m=2**h-1+2**h*frac
        theta=1/m
        scale=root**(-a)
        left,wa,_=solve(a,-1,F(0))
        mid,_,_=solve(a,-1,theta)
        high,wh,_=solve(a,h,theta)
        assert mid<high<left
        z,pa,_,ea,_=pars(a,scale,wa)
        _,_,_,E,W=pars(a,scale,wh)
        approximation,inv,avg=levels(h,theta,E,W)
        stats['parameters']+=1
        # The two adjacent integers are the two possible leaf counts.
        leaves=(m+1)/2
        ll={leaves.numerator//leaves.denominator,-((-leaves.numerator)//leaves.denominator)}
        ok=False
        for count in ll:
            assert count>=2 and abs(2*count-1-m)<2
            # Check a fixed-width interval around the proposed inverse.
            assert above_tree(approximation+20,count,E)
            if approximation>20:assert not above_tree(approximation-20,count,E)
            if not above_tree(inv-D("1e-12"),count,E):ok=True
            stats['tree_orders']+=1
        assert ok
        # Leading coefficient for the difference of the spectral bounds.
        t=num(theta)
        xi=(z-1/z)/2
        derivative=1/xi**2+6*a*pa/(1+pa)**2
        factor=2*xi*(2*pa/(1-pa*pa))/scale/derivative
        lead=factor*ea**2/((2+ea)*(1+ea))
        err=abs((high-mid)/t-lead)
        assert err<5*h*t
        c=ea/(1+ea)
        error=abs((left-high)/t-factor*c*(1+2*h*c*t))
        assert error<10*t
        if h==48:limits.append((err,error))
        if a==1 and frac==F(2,5) and h in (3,7,16,32,48):
            examples.append((h,(high-mid)/t,lead,inv-approximation))
    print(dict(stats),"depth 48, maximum absolute coefficient errors",
          *(f"{max(v):.4g}" for v in zip(*limits)))
    for h,*xs in examples:print(h,*(f"{x:.12f}" for x in xs))
    print("s",round(time.monotonic()-then,2))

if __name__=="__main__":
    if not __debug__:raise RuntimeError("Assertions must be enabled")
    compare()
