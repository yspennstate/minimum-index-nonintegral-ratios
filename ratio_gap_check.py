"""Check explicit gap outside integral incidence families. One-case precision 90 decimal digits.
Numeric comparisons support review. The inequalities require the analytic proof.
"""
from decimal import Decimal as F, getcontext
from itertools import product
import time
getcontext().prec = 90
eps = F(10)**(-64)
started = time.monotonic()
def parameters(a,j,r,z):
    t=z**a
    S,T=2*t/(t*t-1),2*(z*t)/((z*t)**2-1)
    x,y=(t-1)/(t+1),(z*t-1)/(z*t+1)
    H=(z*z+1)/(z*z-1)
    e=y-x
    A=min(3-j,(2-j)*r)*S+min(j,(j+1)*r)*T
    B=min(2-j,(3-j)/r)*S+min(j+1,j/r)*T
    w=H-3*x-j*e
    v=A+B+e
    return w-2*A*e/(v+(v*v-4*A*e).sqrt()),w,S,T,x,e,A,B,H
from fractions import Fraction as Q

def gap(a,j,t0):
    r=F(t0.numerator)/(t0.denominator-t0.numerator)
    theta=F(t0.numerator)/t0.denominator
    low,high=F(2).sqrt(),F("2.7")
    for _ in range(260):
        z=(low+high)/2
        if parameters(a,j,r,z)[0]>0:low=z
        else:high=z
    err,w,S,T,x,e,A,B,H=parameters(a,j,r,z)
    assert abs(err)<eps and 2<z+1/z<3
    R=1+(e-w)/B
    D=(R-1)**2
    assert 1<R and abs((w-A)*R+A)<eps
    assert abs(B*R+(w-e-B))<eps
    assert abs(e-(R-1)*(A/R+B))<eps
    alpha,beta=int(3-j<(2-j)*r),int(j<=(j+1)*r)
    X,Y=alpha*(3-j)*S+beta*j*T,(1-alpha)*(2-j)*S+(1-beta)*(j+1)*T
    c=(R-1)*(R*A+B)+D*(Y-X)
    assert e<c<R*R*e
    assert abs(c-e-D*((1+1/R)*A+Y-X))<eps
    assert abs(R*R*e-c-D*((R+1)*B+X-Y))<eps
    assert c-e+D*((1-alpha)*S-(1-beta)*T)>0
    u=lambda l:(z**l-1)/(z**l+1)
    sig=lambda l:2*z**l/(z**(2*l)-1)
    eta=lambda l:u(l+1)-u(l)
    V=e/eta(a+1)
    assert abs(V-1-e/T)<eps and 1<V<2
    assert 1<R<2
    assert R**2*eta(a+1)<c
    assert (R*R*e-c)/(R**2*e**2)<1/(T+e)
    if a>=2:
        assert (c-e)/e**2<1/(T*(1+S/sig(1)))
        for l in range(1,a):
            g=sig(l)*sig(l+1)/sig(1)
            assert R*eta(l)-g*D/2>c
    if a>=2:
        assert c<eta(a-1)
        assert abs(e/(eta(a-1)/e-1)-T*(1+S/sig(1)))<eps
    U=R**2*x-a*c+D*alpha*S
    P=R*R*e-c+D*(beta*T-alpha*S)
    margin=U-(2-j)*P
    assert margin>0
    assert P>0
    q=3*a+j+theta
    U1=c-e+D*((1-alpha)*S-(1-beta)*T)
    path=lambda i,a,b:u(i)*(a*a+b*b)+sig(i)*(a-b)**2
    diffs=[path(i+1,X,Y)-path(i,X,Y)-2*c for i in range(1,a)
           for X,Y in product((1,R),repeat=2)]
    eps0=min([2*c,P,U1,margin,2*(c-R*R*eta(a+1))]+diffs)
    assert eps0>0
    rho=z+1/z
    xi=(z-1/z)/2
    zeros=[[],[]]
    pos=[]
    # Controls with nonintegral targets can be very close to a zero.
    # Work to 90 digits, separate zeros from possible near misses.
    for typ,(k,W,aa,bb) in enumerate(((j,A,alpha,beta),(j+1,B,1-alpha,1-beta))):
        for h,l in product(range(4-k),range(k+1)):
            charge=D*(aa*(3-k-h)*S+bb*(k-l)*T)
            diff=h*S+l*T-W
            if not charge and abs(diff)<F("1e-65"):
                zeros[typ].append((h,l))
            else:
                score=2*rho*xi*charge+xi*xi*D*(diff**2)
                assert score>F('1e-55')
                pos.append(score)
        assert len(zeros[typ])<=1
    K=2*a+10
    star=min(2*rho*xi*eps0,min(pos))
    ok=False
    if all(zeros):
        u,v=zeros[0][0],zeros[1][0]
        mismatch=max(abs((1-t0)*s-t0*q0) for s,q0 in zip(u,v))
        ok=mismatch==0
        if not ok:assert mismatch>=Q(1,t0.denominator)
    else:
        mismatch=max((1-t0,t0)[i] for i in (0,1) if not zeros[i])
    target=(min(3-j,(2-j)*t0/(1-t0)),min(j,(j+1)*t0/(1-t0)),
            min(2-j,(3-j)*(1-t0)/t0),min(j+1,j*(1-t0)/t0))
    assert ok==all(Q(x).denominator==1 for x in target),(a,j,t0,zeros,target)
    inc=2*star/((q-1)*R**2*(6*K+6))
    v0=rho**2
    bound=(v0+inc/t0.denominator).sqrt() if not ok else rho
    alt=(v0+inc*mismatch.numerator/mismatch.denominator).sqrt() if not ok else rho
    if ok: assert bound==alt==rho
    else:assert alt>=bound>rho
    return ok,rho,bound,alt,star
if __name__=="__main__":
    choices=sorted({Q(k,n) for n in range(2,25) for k in range(1,n)}|{Q(1,10**6),Q(10**6-1,10**6)})
    pairs=[]
    strict=exact=0
    for a,j,y in product((1,2,3,6,12,25),range(3),choices):
        ok,raw,l1,l2,margin=gap(a,j,y)
        if ok:
            exact+=1
            if a==1:pairs.append((j,str(y)))
        else:strict+=1
        if a==1 and y in (Q(1,5),Q(1,4),Q(1,3),Q(1,2),Q(3,5),Q(2,7)):
            print(a,j,y,"base %.12f"%raw,"gap %.6e"%(l1-raw),"alt %.6e"%(l2-raw))
    print("checked",strict+exact,"strict",strict,"exact",exact,pairs)
    assert exact==54
