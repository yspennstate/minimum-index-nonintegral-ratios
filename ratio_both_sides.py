"""Finite port construction on both sides of the sharp two-class tables.

Run next to ratio_frontier.py. Each kernel has exactly 2s vertices and
s(j+theta) long edges. The checks concern the specified rows and routing.
For repeatability one permutation is cyclic. The existence argument for
expanding choices is in the paper and does not rely on this finite sample.
"""
from collections import Counter, defaultdict, deque
from fractions import Fraction as F
from random import Random

from ratio_frontier import verify,neighbors


EXACT=(
    (F(0),F(1,3),F(1,2),F(3,5),F(3,4),F(1)),
    (F(0),F(1,2),F(1)),
    (F(0),F(1,4),F(2,5),F(1,2),F(2,3),F(1))
)


def supply(j,x,length):
    return (j+x if length else 3-j-x)


def seed(j,theta):
    # Return a finite labelled realisation and two edges outside a spanning tree.
    edges=[]
    def add(u,v,w=0):
        edges.append((u,v,int(w)))
    if theta in (0,1):
        classes=[int(theta)]*4
        k=j+int(theta)
        for i in range(4):add(i,(i+1)%4,k>=2)
        add(0,2,k%2)
        add(1,3,k%2)
    elif j==2:
        lab,ee,c,d=seed(0,1-theta)
        return [1-x for x in lab],[(u,v,1-l) for u,v,l in ee],c,d
    elif theta==F(1,2):
        classes=[0,1,0,1]
        for i in range(4):add(i,(i+1)%4,j==1 and i%2==0)
        add(0,2)
        add(1,3,1)
    elif theta==F(1,3):
        classes=[0]*4+[1]*2
        for i in range(4):
            add(i,(i+1)%4)
            add(i,4+i//2)
        add(4,5,1)
    elif theta==F(3,5):
        classes=[0]*4+[1]*6
        for i,(u,v) in enumerate([(0,1),(1,2),(2,3),(3,0),(0,2),(1,3)]):
            add(u,i+4)
            add(v,i+4)
        for i in (4,6,8):add(i,i+1,1)
    else:
        assert theta==F(3,4)
        classes=[0]*2+[1]*6
        for i in range(6):
            add(i+2,i//3)
            add(i+2,(i+1)%6+2,i%2)
    n=len(classes)
    assert F(sum(classes),n)==theta
    tree=set()
    for skip in [-1]+list(range(len(edges))):
        seen={0}
        while True:
            count=len(seen)
            for i,(u,v,l) in enumerate(edges):
                if i==skip:continue
                if (u in seen)!=(v in seen):
                    seen.update([u,v])
                    if skip<0:tree.add(i)
            if count==len(seen):break
        assert len(seen)==n
    c,d=sorted(set(range(len(edges)))-tree)[:2]
    return classes,edges,c,d


def table(j,theta):
    sizes=[1-theta,theta]
    rows={}
    for x in (0,1):
        if not sizes[x]:continue
        ports=[]
        for l in (0,1):
            available=supply(j,x,l)
            across=min(available,supply(j,1-x,l)*sizes[1-x]/sizes[x])
            assert across==int(across)
            ports+=[(1-x,l)]*int(across)+[(x,l)]*(available-int(across))
        assert len(ports)==3
        rows[x]=ports
    return rows


def make(j,theta,s,k,J=2):
    rng=Random(20261218)
    n=2*s
    sizes=[2*(s-k),2*k]
    assert 0<k<s and F(k,s)!=theta
    classes=[0]*sizes[0]+[1]*sizes[1]
    G=[[] for _ in range(n)]
    lengths={}
    template=table(j,theta)
    pools={x:deque(i for i in range(n) if classes[i]==x) for x in template}
    stubs={}
    special=[]
    def edge(u,v,l):
        neighbors(G,u,v)
        lengths[(min(u,v),max(u,v))]=l
    def take(x):
        v=pools[x].popleft()
        assert v not in stubs
        stubs[v]=template[x].copy()
        return v
    def crossing(l):
        return min(sizes[x]*supply(j,x,l) for x in range(2))
    if len(template)==2:
        for x in (0,1):
            for l in (0,1):
                change=crossing(l)-sizes[x]*template[x].count((1-x,l))
                a,b=((x,l),(1-x,l)) if change>0 else ((1-x,l),(x,l))
                opened=[]
                for _ in range(abs(change)):
                    v=take(x)
                    special.append(v)
                    stubs[v].remove(a)
                    if b in template[x]:
                        stubs[v].append(b)
                    else:
                        assert b==(x,l)
                        opened.append(v)
                assert len(opened)%2==0
                for u,v in zip(opened[::2],opened[1::2]):edge(u,v,l)
    else:
        x=int(theta)
        minority=[i for i in range(n) if classes[i]!=x]
        for l in (0,1):
            if supply(j,x,l):
                for u in minority:
                    for _ in range(supply(j,1-x,l)):
                        v=take(x)
                        stubs[v].remove((x,l))
                        edge(u,v,l)
                        special.append(v)
            else:
                assert supply(j,1-x,l)==1
                for u,v in zip(minority[::2],minority[1::2]):edge(u,v,l)
    assert len(set(special))==len(special)
    terminals=[]
    for v in special:
        queue=[(v,0)]
        for u,dep in queue:
            if dep==J:
                terminals.append(u)
                continue
            for _ in range(2):
                x,l=stubs[u].pop()
                w=take(x)
                stubs[w].remove((classes[u],l))
                edge(u,w,l)
                queue.append((w,dep+1))
        assert len(queue)==(1<<(J+1))-1
    assert len(terminals)==(1<<J)*len(special)
    lab,ee,c,d=seed(j,theta)
    groups=min(len(q)//lab.count(x) for x,q in pools.items())
    assert groups>1
    blocks=[[[pools[x].popleft() for x in lab] for _ in range(8)] for i in range(groups//8)]
    D=len(blocks)
    for x,q in pools.items():
        while q:take(x)
    holes=[(u,x,l) for u,ports in stubs.items() for x,l in ports]
    assert len(holes)<=D
    # Select an edge in copy seven, or the outgoing join from seven.
    opened=[]
    spare=defaultdict(list)
    for i,(u,x,l) in enumerate(holes):
        a=classes[u]
        t=next(t for t,(v,w,y) in enumerate(ee)
               if y==l and sorted((lab[v],lab[w]))==sorted((x,a)))
        opened.append(t)
        v,w,_=ee[t]
        z=blocks[i][6][v]
        y=blocks[i][7 if t==c else 6][w]
        if classes[z]!=x:z,y=y,z
        assert (classes[z],classes[y])==(x,a)
        edge(u,z,l)
        spare[a,x,l].append(y)
    perms=[]
    for m in range(6):
        pi=list(range(D))
        if m==0:pi=pi[1:]+pi[:1]
        else:rng.shuffle(pi)
        perms.append(pi)
    for i,group in enumerate(blocks):
        for m,vertices in enumerate(group):
            for t,(v,w,l) in enumerate(ee):
                if m==6 and i<len(opened) and opened[i]==t:continue
                target=vertices[w]
                if t==c:
                    target=group[(m+1)%8][w]
                elif t==d and m<6:
                    target=blocks[perms[m][i]][m][w]
                edge(vertices[v],target,l)
    for l in (0,1):
        for x in (0,1):
            rest=spare[x,x,l]
            assert len(rest)%2==0
            for u,v in zip(rest[::2],rest[1::2]):edge(u,v,l)
        assert len(spare[0,1,l])==len(spare[1,0,l])
        for u,v in zip(spare[0,1,l],spare[1,0,l]):edge(u,v,l)
    verify(G)
    assert len(lengths)==3*s and sum(lengths.values())==j*s+k
    for l in (0,1):
        assert sum(t==l and classes[u]!=classes[v] for (u,v),t in lengths.items())==crossing(l)
    actual=defaultdict(Counter)
    for (u,v),l in lengths.items():
        actual[u][classes[v],l]+=1
        actual[v][classes[u],l]+=1
    sp=set(special)
    for u,x in enumerate(classes):
        assert actual[u][0,1]+actual[u][1,1]==j+x
        if x in template:
            changes=sum((actual[u]-Counter(template[x])).values())
            assert changes==int(u in sp)
        else:
            assert any(v in sp for v in G[u])
    return n,len(special),D,len(holes)


def run():
    records=[]
    s=18000
    for j,targets in enumerate(EXACT):
        for theta in targets:
            for sign in (-1,1):
                k=int(theta*s)+sign
                if 0<k<s:records.append(make(j,theta,s,k))
    print("kernels:",len(records),"vertices:",sum(r[0] for r in records),
          "special vertices:",sum(r[1] for r in records),
          "minimum unused blocks:",min(r[2]-r[3] for r in records))
    # No requirement that s*theta be integral. Use floor and ceiling at
    # every interior target for the next size, coprime to all denominators.
    records=[]
    s+=1
    for j,targets in enumerate(EXACT):
        for theta in targets[1:-1]:
            assert (s*theta).denominator!=1
            for k in (int(s*theta),int(s*theta)+1):
                records.append(make(j,theta,s,k))
    print("incompatible reference kernels:",len(records),
          "vertices:",sum(r[0] for r in records),
          "special vertices:",sum(r[1] for r in records),
          "minimum unused blocks:",min(r[2]-r[3] for r in records))


if __name__=="__main__":
    run()
