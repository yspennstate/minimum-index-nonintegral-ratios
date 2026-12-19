"""Check the end rows, actual forests and branch budgets for the sharper bound.

Standard library only. Finite graphs use six permutations with one cyclic.
Connectivity is checked. No expansion constant is inferred from a sample.
"""
from fractions import Fraction as F
from random import Random

RATIOS = (F(0), F(1,3), F(2,3), F(1), F(2))


def verify(graph):
    for v, row in enumerate(graph):
        assert len(row) == len(set(row)) == 3 and v not in row
        assert all(v in graph[u] for u in row)
    seen = bytearray(len(graph))
    seen[0] = 1
    todo = [0]
    for u in todo:
        for v in graph[u]:
            if not seen[v]:
                seen[v] = 1
                todo.append(v)
    assert all(seen)


def neighbors(G, x, y):
    assert 0 <= x < len(G) and 0 <= y < len(G)
    assert x != y and x not in G[y]
    G[x].append(y)
    G[y].append(x)


def cycle(edge, vertices):
    assert len(vertices) >= 3
    for i, a in enumerate(vertices):
        edge(vertices[i-1], a)


def pairs(edge, vertices):
    assert len(vertices)%2 == 0
    for x,y in zip(vertices[::2],vertices[1::2]):
        edge(x,y)


def block(G, A, B):
    m = len(A)
    assert m == 24
    def link(x,y): neighbors(G,x,y)
    r = F(len(B),m)
    if r == 0:
        cycle(link,A)
    elif r == F(1,3):
        for i,x in enumerate(B):
            for v in A[3*i:3*i+3]:
                link(v,x)
            link(A[3*i],A[3*i-2])
        pairs(link,A[2::3])
    elif r == F(2,3):
        for i,x in enumerate(B):
            link(A[i],x)
            link(A[i],B[i-1])
        for i in range(8):
            link(A[16+i],B[i])
            link(A[16+i],B[i+8])
    elif r == 1:
        for i,x in enumerate(B):
            link(A[i],x)
            link(A[i],B[i-1])
        pairs(link,B)
    else:
        assert r == 2
        for i,x in enumerate(B):
            link(A[i//2],x)
        cycle(link,B)


def exits(G, A, start):
    # Two edge-disjoint paths with distinct terminal ports.
    ports = set(A)
    candidates = []
    frontier = [[start]]
    for _ in range(3):
        nxt = []
        for p in frontier:
            for u in G[p[-1]]:
                if u not in p:
                    if u in ports:
                        candidates.append(p+[u])
                    else:
                        nxt.append(p+[u])
        frontier = nxt
    for p in candidates:
        for q in candidates:
            if set(p[1:]).isdisjoint(q[1:]):
                return p,q
    raise ArithmeticError(start)


def exceptional(G, A, B, base):
    m,t = len(A),len(B)
    def link(x,y): neighbors(G,x,y)
    choices = {}
    if 3*t <= 2*m:
        for i,y in enumerate(B):
            for j in range(3):
                link(y,A[(3*i+j)%m])
        one = [x for x in A if len(G[x])==1]
        two = [x for x in A if len(G[x])==0]
        if one:
            tail = one[0]
            for x in two:
                link(tail,x)
                tail = x
            link(tail,one[1])
            pairs(link,one[2:])
        else:
            if two: cycle(link,two)
    elif t<=m:
        for i,y in enumerate(B):
            link(A[i],y)
            link(A[i],B[i-1])
            choices[y] = A[i]
        for i,x in enumerate(A[t:]):
            link(x,B[2*i])
            link(x,B[2*i+1])
        pairs(link,B[2*(m-t):])
    else:
        assert t<=2*m and (t-m)%2==0
        tips,middle = [],[]
        i=j=0
        for c in range(t-m):
            k = m//(t-m)+int(c<m%(t-m))
            if base==1: assert k>=2
            tips.extend([B[j],B[j+k]])
            choices[B[j]] = A[i]
            choices[B[j+k]] = A[i+k-1]
            middle.extend(B[j+1:j+k])
            for _ in range(k):
                link(B[j],A[i])
                link(B[j+1],A[i])
                i += 1
                j += 1
            j += 1
        assert (i,j)==(m,t)
        cycle(link,tips)
        pairs(link,middle)
    return choices


def certify_rows(G,A,B,base,r,choices):
    # Return an injective assignment of all large negative charges to exits.
    b,p = min(2,3*r), (min(3,2/r) if r else 3)
    sa,sb = set(A),set(B)
    crossing = 0
    assigned = {}
    for v in A:
        assert len(G[v])==2 and all(u in sa or u in sb for u in G[v])
        a = sum(u in sb for u in G[v])
        crossing += a
        if a>b:
            assert a-b<=1
            assigned[v] = v
    for v in B:
        assert len(G[v])==3 and all(u in sa or u in sb for u in G[v])
        a = sum(u in sa for u in G[v])
        assert a>=1
        if a<p:
            if base==2:
                assert p-a<=abs(r-base)
            else:
                assert p-a<=1 and choices[v] in sa and choices[v] in G[v]
                assigned[v]=choices[v]
    assert len(set(assigned.values()))==len(assigned)
    assert crossing == min(2*len(A),3*len(B))
    return assigned


def check_small():
    rows=0
    for m in range(24,121,4):
        A=list(range(m))
        for t in range(0,2*m+1,2):
            B=list(range(m,m+t))
            for r0 in RATIOS:
                r=F(t,m)
                if abs(r-r0)>F(1,3):continue
                if any(min(r,r0)<v<max(r,r0) for v in RATIOS):
                    continue
                G=[[] for _ in range(m+t)]
                choices=exceptional(G,A,B,r0)
                certify_rows(G,A,B,r0,(9*r0+r)/10,choices)
                rows+=1
    for r in RATIOS:
        A=list(range(24))
        B=list(range(24,24+int(r*24)))
        G=[[] for _ in A+B]
        block(G,A,B)
        assert not certify_rows(G,A,B,r,r,{})
        for start in A:
            p,q=exits(G,A,start)
            assert 1<=len(p)-1<=3 and 1<=len(q)-1<=3
    return rows


def forest(h,base,sign,J=2):
    # Deliberately modest generation depth. Test lengths and energy separately.
    A=24*400
    B=int(A*base)+2*sign
    r=F(B,A)
    D=abs(r-base)
    assert 0<r<2 and 0<D<=F(1,3)
    R=A//(1<<(h-1))
    assert R%2==0 and R*(1<<(h-1))==A
    N=2*A-R+B
    m=next(k for k in range(24,A+1,4) if (A-k)%24==0 and k>=3*A*D)
    t=B-int((A-m)*base)
    assert t%2==0 and abs(F(t,m)-base)<=F(1,3) and m<=48+3*A*D
    G=[[] for _ in range(N)]
    a=list(range(A-R,2*A-R))
    b=list(range(2*A-R,N))
    choices=exceptional(G,a[:m],b[:t],base)
    assigned=certify_rows(G,a[:m],b[:t],base,r,choices)
    blocks=[]
    nb=int(24*base)
    for i in range((A-m)//24):
        u=a[m+24*i:m+24*i+24]
        w=b[t+nb*i:t+nb*i+nb]
        block(G,u,w)
        blocks.append(u)
    across=sum(v>=2*A-R for u in a for v in G[u])
    assert across==min(2*A,3*B)
    assert all(len(G[v])==2 for v in a) and all(len(G[v])==3 for v in b)
    assert all(sum(w in range(A-R,2*A-R) for w in G[v])>=1 for v in b)
    # Attach sibling routes, recording paths in units of flow squared.
    sib=[]
    used=set()
    def sibling(u,v):
        assert u!=v and u not in used and v not in used
        used.update([u,v])
        sib.append((u,v))
    num=0
    paths={}
    reserved=[[] for _ in blocks]
    for v in a[:m]:
        todo=[(v,0)]
        cost=F(2)
        for u,l in todo:
            blk=blocks[num]
            start=blk[0]
            sibling(u,start)
            reserved[num].append(start)
            if l<J:
                for path in exits(G,blk,start):
                    assert all(y in G[x] for x,y in zip(path,path[1:]))
                    port=path[-1]
                    reserved[num].append(port)
                    todo.append((port,l+1))
                    cost+=F(len(path)+1,4**(l+1))
            num+=1
        assert len(todo)==(1<<(J+1))-1
        paths[v]=cost
    assert num==m*((1<<(J+1))-1)
    peak=max([paths[p]+(v!=p) for v,p in assigned.items()] or [F(0)])
    assert peak<=8
    free=[[v for v in blk if v not in x] for blk,x in zip(blocks,reserved)]
    rng=Random(31698)
    for j in range(6):
        perm=list(range(len(blocks)))
        if j:rng.shuffle(perm)
        else:perm=perm[1:]+perm[:1]
        for i,k in enumerate(perm):
            sibling(free[i][2*j],free[k][2*j+1])
    pairs(sibling,[v for v in a if v not in used])
    assert len(sib)==A//2 and used==set(a)
    def link(u,v):neighbors(G,u,v)
    pairs(link,list(range(R)))
    for i in range(A//2-R):
        link(i,R+2*i)
        link(i,R+2*i+1)
    for i,(u,v) in enumerate(sib,A//2-R):
        link(i,u)
        link(i,v)
    verify(G)
    assert sum(v<R for u in range(R) for v in G[u])==R
    return N,len(assigned),peak


def run():
    rows=check_small()
    records=[]
    for h in (2,3,6):
        for r0 in RATIOS:
            for sign in (-1,1):
                if (r0==0 and sign<0) or (r0==2 and sign>0):continue
                records.append(forest(h,r0,sign))
    print("exceptional rows:",rows,"block exit pairs:",24*len(RATIOS))
    print("forests:",len(records),"vertices:",sum(v for v,_,_ in records),
          "sources:",sum(k for _,k,_ in records),
          "max squared flow sum:",max(f for _,_,f in records))


if __name__=="__main__":
    run()
