"""Reproduce the figures on rare long paths. Standard library, no network.

Run next to ratio_balanced.py and ratio_scale.py with assertions on.
The graph column contains outward-rounded integer endpoints in millionths.
The level column is a numerical evaluation, not interval arithmetic.
"""
from fractions import Fraction as F
from ratio_balanced import build, enclose
from ratio_scale import solve, num
from decimal import localcontext


def graph_interval(s):
    # a=1 and exactly one long edge. Include the sharp ratios as well.
    h=2
    while (1<<(h+1))-1<s:
        h+=1
    zeta=F(s+1,2**h)-1
    lo,hi=enclose(h,zeta,1)
    G=build(s,1,1)
    assert len(G)==2*s+1
    x=[1]*len(G)
    for step in range(5001):
        y=[sum(x[v] for v in row) for row in G]
        if step%16==0:
            ray=F(sum(v*w for v,w in zip(x,y)),sum(v*v for v in x))
            upper=max(F(w,v) for v,w in zip(x,y))
            assert ray<=upper
            lower=max(F(0),(ray-hi)*s*s)
            higher=(upper-lo)*s*s
            assert lower<=higher
            if higher-lower<F(1,100000):
                scale=10**6
                b=int(lower*scale)
                c=-((-higher*scale)//1)
                assert F(b,scale)<=lower<=higher<=F(c,scale)
                assert c-b<=11
                return h,b,c,step
        x=[v+w for v,w in zip(x,y)]
        if step%24==23 and max(x).bit_length()>150:
            shift=max(x).bit_length()-124
            x=[v>>shift for v in x]
            assert min(x)>0
    raise ArithmeticError(s)


def curves():
    print("s,depth,lower_millionths,upper_millionths,iterations")
    for s in range(4,41):
        print(s,*graph_interval(s),sep=",")
    with localcontext() as ctx:
        ctx.prec=74
        print("depth,sqrt2_times_gain_over_theta")
        for h in [*range(2,17),24,32,48]:
            theta=1/((1+F(2,5))*2**h-1)
            old=solve(1,-1,theta)[0]
            new=solve(1,h,theta)[0]
            assert new>old
            print(h,f"{(new-old)/num(theta):.12f}",sep=",")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    curves()
