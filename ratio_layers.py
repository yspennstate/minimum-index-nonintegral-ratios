"""High precision cross-check of the many-layer bound. No network or dependencies."""
from decimal import Decimal as D,getcontext
from fractions import Fraction as Q
from collections import Counter
import time
getcontext().prec=108
def dec(q):return D(q.numerator)/D(q.denominator)
def setup(h,theta):
    ratio=theta*2**(h-1)/(1-theta*(2**h-1))
    b,p=min(Q(2),3/ratio),min(Q(3),2*ratio)
    return dec(b),dec(p),int(b==2)
def coeff(a,z):
    za=z**a
    H=(z*z+1)/(z*z-1)
    u=(za-1)/(za+1)
    S=2*za/(za*za-1)
    E=(z-1)*(za-1)/(za*z+1)
    W=(H-3*u)/S
    return E,W,S,u,H
def pivots(a,h,b,p,z):
    E,W,S,u,H=coeff(a,z)
    if W<=0:return -1,None
    if W>=E or W>=p:return 1,None
    # Schur complements from last vertex to root, for the eigenvalue zero
    turn=[None]*(h+1)
    turn[h]=p/(p-W)
    for i in range(h-1,0,-1):
        f=b if i==h-1 else D(2)
        t=1-W-f*(turn[i+1]-1)
        if t<=0:return 1,None
        turn[i]=1/t
    return W-E+2*(turn[1]-1),turn
def solve(a,h,theta):
    b,p,beta=setup(h,theta)
    lo=D(2).sqrt(); hi=D('2.64')
    for _ in range(306):
        z=(lo+hi)/2
        v,t=pivots(a,h,b,p,z)
        if v>0:lo=z
        else:hi=z
    err,t=pivots(a,h,b,p,z)
    assert abs(err)<D('1e-52'),(a,h,theta,z,err)
    E,W,S,u,H=coeff(a,z)
    e=S*E
    x=[D(1)]
    for i in range(1,h+1):x.append(x[-1]*t[i])
    d=[D(0)]+[x[i]-x[i-1] for i in range(1,h+1)]
    tol=D('1e-47')
    def eq(l,r):assert abs(l-r)<tol,(a,h,theta,l,r)
    assert all(d[k]>0 for k in range(1,h+1))
    assert all(2*d[k]<d[k-1] for k in range(2,h+1))
    for i in range(1,h):eq(W*x[i],d[i]-(2 if i<h-1 else b)*d[i+1])
    eq(W*x[h],p*d[h])
    eq(2*d[1],E-W)
    assert 0<W<E/(2**h-1) and 0<E<D(1)/3 and x[h]<1+E
    # Compare one compressed level: the remaining endpoint has only backward and same-class edges.
    assert pivots(a,h-1,*setup(h-1,theta)[:2],z)[0]<0
    A=[D(0)]*(h+1); B=A.copy()
    A[h]=(1-beta)*d[h]**2; A[h-1]=beta*d[h]**2
    P=W*x[h]**2-3*A[h]
    for i in range(h-1,0,-1):
        B[i]=P-W*x[i]**2+3*A[i]
        A[i-1]=d[i]**2+P-W*x[i]**2+2*A[i]
        eq(A[i-1]+A[i],d[i]**2+B[i])
        assert B[i]>0 and A[i-1]>2*A[i]
    eq(A[h-1]+A[h],d[h]**2)
    delta=P-W+2*A[0]; c=e+S*delta; lam=delta/E**2
    U=(x[h]-1)/E; X=W/E
    assert D(1)/3<U<1 and U-D(4)/27<lam<1
    eq(P*S,c*dec(theta))
    eq(delta,sum(2**i*d[i]**2 + W*(2**i-1)*d[i]*(x[i]+x[i-1]) for i in range(1,h+beta))+(1-beta)*W*(2**h-1)*d[h]*x[h-1])
    for i in range(1,h+1):
        assert 2*(u*x[i]**2-a*c+S*A[i])-S*B[i]>0
        eq(W*x[i]**2-3*A[i]+B[i],P)
    assert 2*(u-a*c)-(c-e)+S*A[0]>0
    # Extreme endpoint pair controls all shorter increments by concavity
    minslack=D(1000)
    for i in range(1,a+1+2):
        y=z**i
        de=(z*y-1)/(z*y+1)-(y-1)/(y+1)
        g=(z-1/z)/2*2*y/(y*y-1)*2*z*y/((z*y)**2-1)
        if i<a:
            gap=min(de,x[h]*de-g*(x[h]-1)**2/2)-c
        elif i>a:gap=c-x[h]**2*de
        else:continue
        assert gap>0,(a,h,theta,i,gap)
        minslack=min(minslack,gap/e)
    return [lam,U,X*(2**h-1),minslack, (2*(u-a*c)-(c-e)+S*A[0])/(e*E)],z+1/z
def main():
    start=time.perf_counter()
    out=[]; stats=Counter()
    for h in [2,3,4,5,6,7,8,10,12,16,20,32,48,64]:
        for a in [1,2,3,4,8,16,35,55] if h<=8 else [1,2,3,17]:
            for l in [Q(1),Q(3,2),Q(2),Q(5,2),Q(3)-Q(1,10**8),Q(3),Q(3)+Q(1,10**8),Q(4),Q(6),Q(13),Q(10**5)]:
                theta=l/(l*(2**h-1)+2**h)
                vals,root=solve(a,h,theta)
                out.append(vals)
                stats["full" if l<=3 else "residual"]+=1
                if h in (2,3,8,64) and a==1 and l in (1,2,3,6):
                    print("sharp",h,theta,str(root)[:30])
    print("models",len(out),dict(stats))
    for i,name in enumerate(("lambda","U","N*X","adj_slack","degree_slack")):
        vals=[v[i] for v in out]
        print(name,"min",str(min(vals))[:35],"max",str(max(vals))[:35])
    print("seconds",round(time.perf_counter()-start,2))
if __name__=="__main__":main()
