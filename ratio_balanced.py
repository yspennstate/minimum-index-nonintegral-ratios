"""An independent finite check using the actual adjacency matrices.
Standard library only, no network. Do not run Python with -O.
"""
from collections import Counter
from decimal import Decimal as D, localcontext
from fractions import Fraction as Q
import time

def build(s, k, a):
    # k = s theta. First produce a kernel, then actually subdivide.
    G=[[] for _ in range(2*s)]
    tips=[]
    def join(u,v):
        assert u!=v and u not in G[v] and v not in G[u]
        G[v].append(u)
        G[u].append(v)
    def binary(u,leaves):
        if leaves==1:
            tips.append(u)
            return u+1
        half=leaves//2
        join(u,u+1)
        last=binary(u+1,half)
        join(u,last)
        return binary(last,leaves-half)
    whole,extra=divmod(s+k,2*k)
    roots=[]
    v=0
    for i in range(2*k):
        roots.append(v)
        v=binary(v,whole+(i<extra))
    assert v==2*s and len(tips)==s+k
    for u,v in zip(tips,tips[1:]+tips[:1]):join(u,v)
    short=[(u,v) for u,row in enumerate(G) for v in row if u<v]
    long=list(zip(roots[::2],roots[1::2]))
    for u,v in long:join(u,v)
    assert all(len(row)==3 for row in G)
    G=[[] for _ in G]
    for length,pairs in ((a,short),(a+1,long)):
        for u,v in pairs:
            for _ in range(length-1):
                t=len(G)
                G.append([])
                join(u,t)
                u=t
            join(u,v)
    n=(3*a-1)*s+k
    assert len(G)==n and sum(map(len,G))==2*(n+s)
    assert all(len(row) in (2,3) for row in G)
    seen={0}
    q=[0]
    for u in q:
        for v in G[u]:
            if v not in seen:
                seen.add(v)
                q.append(v)
    assert len(q)==n
    return G

def residual(test,h,zeta,a,bracket=False):
    # Eliminate subdivided paths at a proposed spectral radius.
    if type(test)==D:zeta=D(zeta.numerator)/zeta.denominator
    path=[0,1]
    for _ in range(a):path.append(test*path[-1]-path[-2])
    W=3*(path[a-1]+1)-test*path[a]
    E=path[a-1]+1-path[a]*(path[a]+1)/path[a+1]
    b,p=min(2,6*zeta),min(3,1/zeta)
    x=1
    d=(E-W)/2
    for i in range(1,h):
        x+=d
        if bracket:assert x>0 and d>0
        elif d<=0:return -1
        d=(d-W*x)/(b if i==h-1 else 2)
    if bracket:assert d>0 and x+d>0
    return p*d-W*(x+d)

def enclose(h,zeta,a):
    with localcontext() as ctx:
        ctx.prec=64
        lo,hi=D(2),D(3)
        for _ in range(130):
            x=(lo+hi)/2
            if residual(x,h,zeta,a)>0:hi=x
            else:lo=x
        scale=10**21
        point=int(x*scale)
        L=Q(point,scale)
        U=Q(point+1,scale)
        assert residual(L,h,zeta,a,True)<0<residual(U,h,zeta,a,True)
        return L,U

def iterate(G,lo,hi):
    x=[1]*len(G)
    for step in range(2049):
        y=[x[r[0]]+x[r[1]]+(x[r[2]] if len(r)>2 else 0) for r in G]
        if step%16==0:
            if all(b*hi.denominator<a*hi.numerator for a,b in zip(x,y)):
                if sum(a*b for a,b in zip(x,y))*lo.denominator>sum(a*a for a in x)*lo.numerator:
                    return step
        x=[a+2*b for a,b in zip(y,x)]
        if step%48==47 and max(x).bit_length()>280:
            shift=max(x).bit_length()-200
            x=[a>>shift for a in x]
            assert min(x)>0
    raise ArithmeticError(('bound not witnessed',len(G),float(lo),float(hi)))

def check():
    start=time.monotonic()
    count=Counter()
    for s in range(4,41):
        for k in range(1,(s-1)//3+1):
            h=2
            while k*(2**(h+1)-1)<s:h+=1
            zeta=(Q(s,k)+1)/2**h-1
            if zeta in (Q(1,6),Q(1,3),Q(1,2),Q(1)):continue
            assert 0<zeta<1
            for a in (1,2,3,4):
                G=build(s,k,a)
                L,U=enclose(h,zeta,a)
                width=Q(k,s)**2/2**(a//2)
                steps=iterate(G,U,L+width)
                count['checked']+=1
                count['unequal tree orders']+=int(bool((s+k)%(2*k)))
                count['vertices']+=len(G)
                count['edges']+=sum(map(len,G))//2
                count['max updates']=max(count['max updates'],steps)
                count['max n']=max(count['max n'],len(G))
    print(dict(count),'sec',round(time.monotonic()-start,2))

if __name__=="__main__":
    if not __debug__:raise RuntimeError("Assertions must be enabled")
    check()
