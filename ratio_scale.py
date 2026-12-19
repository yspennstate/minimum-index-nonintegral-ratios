"""Independent checks of the gap scale. Python standard library, no network.

Compute w = (z - sqrt(2)) 2^(a/2) from the start. The cancelled formulas
stay well conditioned even at a=10000. a=None means the limit, not an
integer sample. The branch test eliminates from the first row.
The variable t in this file is the fraction theta in the paper.
All assertions should be enabled. No arguments or inputs are needed.
"""
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from collections import Counter
import time

getcontext().prec=74
root=D(2).sqrt()
tol=D("1e-35")
one,zero=D(1),D(0)

def num(x):
    return D(x.numerator)/x.denominator

def model(k,t):
    # k<0 denotes two classes with j=-1-k, k>=2 denotes k+1 levels.
    if k<0:
        j=-k-1
        def sat(c,d):return num(min(c,d*t/(1-t))) if t<1 else D(c if d else 0)
        def rev(c,d):return num(min(d,c*(1-t)/t)) if t>0 else D(d if c else 0)
        return sat(3-j,2-j),sat(j,j+1),rev(3-j,2-j),rev(j,j+1)
    r=2**k
    last=1-(r-1)*t
    fwd=num(min(2,6*last/(r*t)))
    back=num(min(3,r*t/last)) if last else D(3)
    return fwd,back

def pars(a,scale,w):
    dz=scale*w
    z=root+dz
    factor=(1+dz/root)**a if a else one
    p=scale/factor
    T=(1-p*p)/(z-p*p/z)
    E=(z-1)*(1-p)/(z+p)
    W=3*(1-p)-w*(2*root+dz)*factor*(1-p*p)/(z*z-1)
    return z,p,T,E,W

def positive(k,cap,T,E,W):
    if k<0:
        h,l,b,g=cap
        A,B=h+l*T,b+g*T
        first=(-1-k)*E+A-W
        return first>0 and first*((-k)*E+B-W)>A*B
    b,p=cap
    pivot=E+2-W
    if pivot<=0:return False
    for i in range(1,k):
        f=2 if i<k-1 else b
        pivot=1+f-W-2/pivot
        if pivot<=0:return False
    return pivot*(p-W)>b*p

@lru_cache(None)
def solve(a,k,t):
    cap=model(k,t)
    scale=root**(-a) if a else zero
    lo,hi=D(0),D(2)
    for _ in range(196):
        w=(lo+hi)/2
        z,p,T,E,W=pars(a,scale,w)
        if positive(k,cap,T,E,W):hi=w
        else:lo=w
    assert 0<w<2 and 0<E<D(1)/3
    assert positive(k,cap,*pars(a,scale,hi)[2:])
    assert not positive(k,cap,*pars(a,scale,lo)[2:])
    # All prices below are divided by S.
    S=2*p/(1-p*p)
    u=(1-p)/(1+p)
    if k<0:
        h,l,b,g=cap
        j=-1-k
        A,B=h+l*T,b+g*T
        R=(1+((j+1)*E-W)/B) if B>1 else A/(A+j*E-W)
        assert 1<R<2 and abs(E-(R-1)*(A/R+B))<tol
        assert abs((W-j*E)*R-A*(R-1))<tol
        assert abs((j+1)*E-W-B*(R-1))<tol
        aa=([0,1] if 0<t<1 and (3-j)*(1-t)==(2-j)*t else [int((3-j)*(1-t)<(2-j)*t)])
        bb=([0,1] if 0<t<1 and j*(1-t)==(j+1)*t else [int(j*(1-t)<=(j+1)*t)])
        top=R
        for alpha,beta in product(aa,bb):
            assert alpha<=beta
            X,Y=alpha*(3-j)+beta*j*T,(1-alpha)*(2-j)+(1-beta)*(j+1)*T
            r=(R-1)**2
            c=(R-1)*(R*A+B)+r*(Y-X)
            P=R*R*E-c+r*(beta*T-alpha)
            assert P>0 and c>E and c-E+r*((1-alpha)-(1-beta)*T)>0
            assert R*R*u+S*(alpha*r-(a or 0)*c-(2-j)*P)>0
            assert R*R*E/(1+E/T)<c,(a,k,t,R,E,T,c,alpha,beta)
            if a!=1:assert c<E*(1+(E/T)/(1+S*(z-1/z)/2))
    else:
        b,p0=cap
        assert 0<W<E
        x=[one]*(k+1)
        x[k-1]=1-W/p0
        for i in reversed(range(1,k)):
            f=b if i==k-1 else 2
            x[i-1]=(1+f-W)*x[i]-f*x[i+1]
        x=[v/x[0] for v in x]
        d=[zero]+[x[i]-x[i-1] for i in range(1,k+1)]
        assert all(dd>0 for dd in d[1:])
        assert abs(2*d[1]-E+W)<tol
        top=x[k]
        for beta in ([0,1] if b==2 and p0==3 else [int(b==2)]):
            A=[zero]*(k+1)
            A[k]=(1-beta)*d[k]*d[k]
            A[k-1]=beta*d[k]*d[k]
            P=W*top**2-3*A[k]
            for i in range(k-1,0,-1):
                refund=P-W*x[i]**2+3*A[i]
                A[i-1]=d[i]**2+refund-A[i]
                assert refund>0 and A[i-1]>2*A[i]
            c=E+P-W+2*A[0]
            assert abs(P-c*num(t))<tol and c>E
            assert 2*(u-(a or 0)*S*c)-S*(c-E-A[0])>0
            assert top*top*E/(1+E/T)<c
            if a!=1:assert c<E*(1+(E/T)/(1+S*(z-1/z)/2))
    if a is None:assert top<D(4)/3
    return w*(1-1/(root*z)),w,top

def reject_wrong_boundary():
    # At j=2 and t=1 the short supply vanishes on both sides.
    # Just before that endpoint only Y can be charged for short ends.
    # The formal alpha=1 extension at the endpoint would even put
    # the LONGER edge price on the wrong side of the strict inequality.
    t=F(1)
    h,l,b,g=model(-3,t)
    assert (h,l,b,g)==(0,2,0,0)
    w=solve(None,-3,t)[1]
    z,p,T,E,W=pars(None,zero,w)
    R=2*T/(2*T-E)
    true_price=(R-1)*R*2*T-(R-1)**2*2*T
    false_price=true_price-(R-1)**2
    assert false_price < R*R*E/(1+E/T) < true_price

def check():
    reject_wrong_boundary()
    start=time.monotonic()
    qs={-1:[0,F(1,3),F(1,2),F(3,5),F(3,4),1],
        -2:[0,F(1,2),1],
        -3:[0,F(1,4),F(2,5),F(1,2),F(2,3),1]}
    for h in (2,3,5,8,16,32):
        qs[h]=[F(r,r*(2**h-1)+2**h) for r in (1,2,3,6)]+[F(1,2**h-1)]
    count=Counter()
    bounds=[]
    for k,cuts in qs.items():
        cuts=[F(x) for x in cuts]
        points=set(cuts)
        if k==-2:points.update((F(1,3),F(2,3)))
        for left,right in zip(cuts,cuts[1:]):
            points.update(left+t*(right-left) for t in (F(1,10**8),F(1,2),1-F(1,10**8)))
        for t in sorted(points):
            limit=solve(None,k,t)[0]
            for a in (1,2,3,7,16,50,128,512,10000):
                scaled,_,_=solve(a,k,t)
                count['finite']+=1
                if a>=512:assert abs(scaled-limit)<tol
                if t in cuts:continue
                left=max(z for z in cuts if z<t)
                before=solve(a,k,left)[0]
                if t-left<(cuts[-1]-cuts[0])/10**5:
                    slope=(before-scaled)/num(t-left)
                    assert slope>0
                    bounds.append(slope)
            count['limits']+=1
    print("finite",count['finite'],"limits",count['limits'],
          "right slopes",len(bounds),f"{min(bounds):.6g} to {max(bounds):.6g}")
    print("elapsed",round(time.monotonic()-start,3),"s")
if __name__=="__main__":
    if not __debug__:raise RuntimeError("Assertions must be enabled")
    check()
