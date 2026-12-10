"""Independent exact rational model; not native Q40 or renderer execution."""
from fractions import Fraction as F
from random import Random
from collections import defaultdict
r=Random(369)

def solve(A,b):
    n=len(b); M=[[F(i==j)-A[i][j] for j in range(n)]+[b[i]] for i in range(n)]
    for i in range(n):
        p=next(k for k in range(i,n) if M[k][i]); M[i],M[p]=M[p],M[i]
        d=M[i][i]; M[i]=[z/d for z in M[i]]
        for k in range(n):
            if k==i: continue
            q=M[k][i]; M[k]=[a-q*b for a,b in zip(M[k],M[i])]
    return [row[-1] for row in M]

def scc(n,edges):
    out=[[] for _ in range(n)]; inc=[[] for _ in range(n)]
    for a,b in edges: out[a].append(b); inc[b].append(a)
    seen=set(); finish=[]
    for root in range(n):
        if root in seen: continue
        stack=[(root,False)]
        while stack:
            v,exit=stack.pop()
            if exit: finish.append(v); continue
            if v in seen: continue
            seen.add(v); stack.append((v,True))
            stack.extend((u,False) for u in out[v] if u not in seen)
    c={}; groups=[]
    for root in reversed(finish):
        if root in c: continue
        i=len(groups); group=[]; stack=[root]; c[root]=i
        while stack:
            v=stack.pop(); group.append(v)
            for u in inc[v]:
                if u not in c: c[u]=i; stack.append(u)
        groups.append(sorted(group))
    assert all(c[a]<=c[b] for a,b in edges)
    return c,groups,out

def reaches(n,edges,a):
    seen={a}; todo=[a]
    while todo:
        v=todo.pop()
        for x,y in edges:
            if x==v and y not in seen: seen.add(y);todo.append(y)
    return seen

scc_checks=0
for _ in range(300):
    n=r.randrange(1,14); edges=[(a,b) for a in range(n) for b in range(n) if r.randrange(5)==0]
    c,groups,_=scc(n,edges); reach=[reaches(n,edges,a) for a in range(n)]
    for a in range(n):
        for b in range(n):
            assert (c[a]==c[b]) == (a in reach[b] and b in reach[a]); scc_checks+=1
print('SCC reachability checks',scc_checks)

edits=0; cold_checks=0; solved_total=0; cold_total=0
for _ in range(80):
    n=12; edges=[]
    for a in range(0,n,2): edges.extend([(a,a+1),(a+1,a)])
    for a in range(n):
        for b in range(n):
            if a//2<b//2 and r.randrange(12)==0: edges.append((a,b))
    c,groups,out=scc(n,edges); w={e:F(r.randrange(3),32) for e in edges}
    b=[F(r.randrange(3),4) for _ in range(n)]
    def cold():
        A=[[w.get((j,i),F(0)) for j in range(n)] for i in range(n)]
        return solve(A,b)
    field=[F(0)]*n
    def update(dirty):
        count=0
        while dirty:
            i=min(dirty); dirty.remove(i); group=groups[i]; count+=1
            A=[[w.get((a,v),F(0)) for a in group] for v in group]
            rhs=[b[v]+sum(w.get((a,v),F(0))*field[a] for a in range(n) if c[a]!=i) for v in group]
            for v,z in zip(group,solve(A,rhs)):
                if z!=field[v]:
                    field[v]=z; dirty.update(c[u] for u in out[v] if c[u]!=i)
        return count
    update(set(range(len(groups))));assert field==cold();cold_checks+=1
    for _ in range(15):
        if r.randrange(2):
            v=r.randrange(n);b[v]=F(r.randrange(5),4);dirty={c[v]}
        else:
            e=r.choice(edges);w[e]=F(r.randrange(3),32);dirty={c[e[1]]}
        solved_total+=update(dirty);cold_total+=len(groups)
        assert field==cold();edits+=1;cold_checks+=1
print('passive local edits',edits,'cold equalities',cold_checks,'component solves',solved_total,'cold component solves',cold_total)

# Algebraic RS majorant: the magnitude of unit phase is one.
# tau stands for the exact positive 2*pi; no numerical trig premise.
for _ in range(2000):
    z=F(r.randrange(1,50),r.randrange(1,20)); rr=z+F(r.randrange(50),r.randrange(1,20))
    nu=F(r.randrange(100),r.randrange(1,20)); tau=F(r.randrange(1,50),r.randrange(1,20))
    re=z/(tau*rr**3); im=z*nu/rr**2
    prior=1/(tau*z*z)+nu/z
    assert re*re+im*im<=prior*prior
print('RS squared magnitude majorant checks',2000)

# Per-source revision retention versus whole-observation stamp.
for _ in range(500):
    gens=[0,0,0]; values=[F(r.randrange(10),10) for _ in gens]
    cache=list(zip(gens,values)); revision=0; stamp=(revision,sum(values))
    i=r.randrange(3);values[i]+=F(1,10);gens[i]+=1;revision+=1
    assert stamp[0]!=revision
    reused=[v if g==gens[j] else None for j,(g,v) in enumerate(cache)]
    assert sum(v is not None for v in reused)==2
    reused[i]=values[i];assert sum(reused)==sum(values)
print('per-source admission invalidation checks',500)
