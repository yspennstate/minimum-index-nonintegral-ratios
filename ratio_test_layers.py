"""Verify the sharp ratios with actual graphs and exact arithmetic, offline.
Uses only the Python standard library. Run with assertions enabled.
"""
from collections import Counter, deque
from fractions import Fraction as Q
from itertools import product
import time

def kernel(h, ell, k):
    # Build bottom-up, independently of the charge recursion.
    r = 2**h
    L = {1:2*r,2:r,3:2*r,6:r}[ell]*k
    M = (r if ell < 3 else 3*r)*k
    V = list(range(L))
    W = list(range(L,L+M))
    layers = [None]*(h+1)
    layers[h],layers[h-1] = V,W
    short = []
    cycle = [(i,(i+1)%L) for i in V]
    chords = [(i,i+L//2) for i in range(L//2)]
    if ell == 1:
        short.extend(cycle)
        short.extend((i,W[i//2]) for i in V)
    elif ell == 2:
        for i,j in cycle:
            short.extend([(i,W[i]),(W[i],j)])
        short.extend(chords)
    else:
        w = iter(W)
        for i,j in cycle+chords:
            path = [i,next(w)]
            if ell == 6: path.append(next(w))
            path.append(j)
            short.extend(zip(path,path[1:]))
        assert next(w,None) is None
    count = M+L
    for i in range(h-2,-1,-1):
        child = layers[i+1]
        assert len(child)%2 == 0
        layers[i] = list(range(count,count+len(child)//2))
        short.extend((v,count+j//2) for j,v in enumerate(child))
        count += len(layers[i])
    roots = layers[0]
    long = list(zip(roots[::2],roots[1::2]))
    theta = Q(ell,(r-1)*ell+r)
    assert count == 2*k*theta.denominator and len(long) == k*theta.numerator
    return layers,short,long,theta

def expand(h, ell, k, a, perturb=False):
    levels,short,long,theta = kernel(h,ell,k)
    s = k*theta.denominator
    c = {v:i for i,vs in enumerate(levels) for v in vs}
    assert len(c)==2*s
    ends = [Counter() for _ in c]
    for u,v in short+long:
        ends[u][c[v]]+=1
        ends[v][c[u]]+=1
    for v,i in c.items():
        if i==0: expect = {0:1,1:2}
        elif i<h-1: expect = {i-1:1,i+1:2}
        elif i==h-1:
            b = min(2,6//ell)
            expect = {i-1:1,i:2-b,i+1:b}
        else:
            p = min(3,ell)
            expect = {i-1:p,i:3-p}
        assert dict(ends[v])=={j:x for j,x in expect.items() if x}
    if perturb:
        # Move one subdivision vertex off a matched root edge.
        # A new long edge shares an end with an intact long edge,
        # forcing strict inequality if the theorem is correct.
        assert len(long)>=2
        j=next(i for i,e in enumerate(short) if long[1][0] in e)
        short[j],long[0]=long[0],short[j]
    graph = [[] for _ in c]
    for length,edges in ((a,short),(a+1,long)):
        for u,v in edges:
            path = [u]+list(range(len(graph),len(graph)+length-1))+[v]
            graph.extend([] for _ in range(length-1))
            for w,x in zip(path,path[1:]):
                assert x!=w and x not in graph[w]
                graph[w].append(x)
                graph[x].append(w)
    assert len(graph)==s*(3*a-1)+k*theta.numerator
    assert sum(map(len,graph))==2*(len(graph)+s)
    assert all(len(adj)==(3 if i<2*s else 2) for i,adj in enumerate(graph))
    seen = {0}
    q = deque([0])
    while q:
        for x in graph[q.popleft()]:
            if x not in seen:
                q.append(x)
                seen.add(x)
    assert len(seen)==len(graph)
    return graph

def cells(graph):
    # Start with no labels. Split by multisets of neighbor colors.
    color = [0]*len(graph)
    n = 1
    while True:
        d = {}
        new = []
        for v,N in enumerate(graph):
            key = color[v],tuple(sorted(color[w] for w in N))
            new.append(d.setdefault(key,len(d)))
        color = new
        if len(d)==n: break
        n=len(d)
    rows = [None]*n
    count = [0]*n
    for v,N in enumerate(graph):
        nbr = Counter(color[w] for w in N)
        i = color[v]
        if rows[i] is None: rows[i]=nbr
        assert rows[i]==nbr
        count[i]+=1
    assert all(count[i]*m==count[j]*rows[j][i]
               for i,r in enumerate(rows) for j,m in r.items())
    return count,rows

def above(test, count, rows):
    # Is test strictly larger than the largest eigenvalue?
    # For an equitable partition the Perron vector lifts to the whole graph.
    # Check positive definiteness in weighted coordinates by leading minors,
    # using fraction-free elimination on an integer symmetric matrix.
    n = len(rows)
    x,y=test.numerator,test.denominator
    A = [[count[i]*((x if i==j else 0)-y*rows[i][j]) for j in range(n)] for i in range(n)]
    last=1
    for i in range(n):
        d=A[i][i]
        if d<=0:return False
        for j in range(i+1,n):
            for k in range(j,n):
                v,rem=divmod(d*A[j][k]-A[i][j]*A[i][k],last)
                assert rem==0
                A[j][k]=v
        last=d
    return True

def forward(test,h,ell,a,check=False):
    # Recurrence on the actual adjacency eigenvalue. No exp or square roots.
    path = [0,1]
    for j in range(1,a+1):path.append(test*path[-1]-path[-2])
    W=3*(path[a-1]+1)-test*path[a]
    E=(path[a-1]+1)-path[a]*(path[a]+1)/path[a+1]
    b,p=min(2,6//ell),min(3,ell)
    x=1
    d=(E-W)/2
    for j in range(1,h):
        x+=d
        if check:assert x>0 and d>0
        elif d<=0:return -1
        d=(d-W*x)/(b if j==h-1 else 2)
    if check:assert d>0 and x+d>0
    return p*d-W*(x+d)

def enclosure(h,ell,a):
    # Use decimals to find candidates. Both endpoints are then certified
    # by exact arithmetic on the trial vector and the independent graph.
    from decimal import Decimal as D, localcontext
    with localcontext() as ctx:
        ctx.prec=76
        lo,hi=D(2),D(3)
        for _ in range(176):
            x=(lo+hi)/2
            if forward(x,h,ell,a)>0:hi=x
            else:lo=x
        scale=10**30
        point=int(x*scale)
        L=Q(point,scale)
        U=Q(point+1,scale)
        assert forward(L,h,ell,a,True)<0<forward(U,h,ell,a,True)
        return L,U

def lower_test(G,goal):
    # Sparse power iteration gives candidates only. The actual test is
    # an exact integer comparison of the Rayleigh quotient with goal.
    x=[1]*len(G)
    for step in range(1025):
        y=[x[r[0]]+x[r[1]]+(x[r[2]] if len(r)>2 else 0) for r in G]
        if step%8==0:
            if sum(a*b for a,b in zip(x,y))*goal.denominator>sum(a*a for a in x)*goal.numerator:
                return step
        x=[a+2*b for a,b in zip(y,x)]
        if step%48==47 and max(x).bit_length()>280:
            shift=max(x).bit_length()-200
            x=[a>>shift for a in x]
    raise ArithmeticError(('no vector found',len(G),goal))

def run():
    start=time.monotonic()
    stats=Counter()
    for h,ell,a in product((2,3,4,5,6,7),(1,2,3,6),(1,2,3)):
        L,U=enclosure(h,ell,a)
        stats['brackets']+=1
        for k,defect in ((1,False),(2,False),(2,True)):
            G=expand(h,ell,k,a,defect)
            if not defect:
                count,rows=cells(G)
                assert len(rows)<=80
                stats['maxClasses']=max(stats['maxClasses'],len(rows))
                assert not above(L,count,rows) and above(U,count,rows)
                stats['equal']+=1
            else:
                # A lower bound strictly bigger than the sharp endpoint
                # also detects numerical or structural false positives.
                steps=lower_test(G,U+Q(1,10**26))
                stats['maxSteps']=max(stats['maxSteps'],steps)
                stats['defects']+=1
            stats['vertices']+=len(G)
            stats['edges']+=sum(map(len,G))//2
            stats['maxVertices']=max(stats['maxVertices'],len(G))
        if h in (2,3,7) and a==1:
            print('depth',h,'incidence ratio',ell,'lower',L,'width',U-L)
    print('verified',dict(stats),'seconds',round(time.monotonic()-start,2))

if __name__=='__main__':run()
