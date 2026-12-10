"""Independent exact rational and Q40 comparison model; not Rust execution."""
from fractions import Fraction as F
from random import Random
from itertools import product
S=1<<40
r=Random(369)

def box(x):
    x=F(x)*S
    return x.numerator//x.denominator,-(-x.numerator//x.denominator)
def add(a,b): return a[0]+b[0],a[1]+b[1]
def mul(a,b):
    p=[x*y for x in a for y in b]
    return min(p)//S,-(-max(p)//S)
def div(a,b):
    assert b[0]>0
    p=[F(x*S,y) for x in a for y in b]
    lo,hi=min(p),max(p)
    return lo.numerator//lo.denominator,-(-hi.numerator//hi.denominator)
def solve(t,b):
    t=[row[:] for row in t]; b=b[:]; n=len(b)
    for k in range(n):
        p=(S-t[k][k][1],S-t[k][k][0]); b[k]=div(b[k],p)
        for j in range(k+1,n): t[k][j]=div(t[k][j],p)
        for i in range(k+1,n):
            w=t[i][k]
            b[i]=add(b[i],mul(w,b[k]))
            for j in range(k+1,n): t[i][j]=add(t[i][j],mul(w,t[k][j]))
    for i in reversed(range(n)):
        for j in range(i+1,n): b[i]=add(b[i],mul(t[i][j],b[j]))
    return b

def exact(t,b):
    n=len(b); a=[[F(i==j)-t[i][j] for j in range(n)]+[b[i]] for i in range(n)]
    for k in range(n):
        p=a[k][k]; a[k]=[v/p for v in a[k]]
        for i in range(n):
            if i!=k:
                p=a[i][k]; a[i]=[v-p*w for v,w in zip(a[i],a[k])]
    return [v[-1] for v in a]
def contains(b,x): return F(b[0],S)<=x<=F(b[1],S)
def meet(a,b):
    z=max(a[0],b[0]),min(a[1],b[1]); assert z[0]<=z[1]; return z

# Independent fine physical quadrature: four point samples per plane.
# Rational pi surrogate 22/7, declared solely for exact model arithmetic.
pts=list(product([F(1,2),F(3,2)],repeat=2))*2
planes=[0]*4+[1]*4
coarse=[list(range(4)),list(range(4,8))]
fine=[[0,1],[2,3],[4,5],[6,7]]
finest=[[i] for i in range(8)]
checks=dict(schur=0,coarse=0,fine=0,meet=0,probe=0,nonuniform=0)
for _ in range(120):
    gap=F(r.randrange(3,9)); rho=[F(r.randrange(1,7),8) for _ in range(2)]
    emission=[F(r.randrange(0,8),8) for _ in range(2)]
    blocker=r.choice([None,F(1,2),F(1),F(3,2)])
    t=[]
    for i,(x,y) in enumerate(pts):
        row=[]
        for j,(u,v) in enumerate(pts):
            visible=planes[i]!=planes[j] and (blocker is None or (x+u)/2>blocker)
            rr=gap*gap+(x-u)**2+(y-v)**2
            row.append(rho[planes[i]]*gap*gap/rr**2/F(22,7) if visible else F(0))
        t.append(row)
    b=[emission[p] for p in planes]; truth=exact(t,b)
    if len(set(truth[:4]))>1 or len(set(truth[4:]))>1: checks['nonuniform']+=1
    old=None; old_groups=None
    for groups in (coarse,fine,finest):
        bounds=[]; es=[]
        for g in groups:
            es.append(box(b[g[0]])); row=[]
            for h in groups:
                masses=[sum(t[i][j] for j in h) for i in g]
                row.append((box(min(masses))[0],box(max(masses))[1]))
            bounds.append(row)
        z=solve(bounds,es)
        for k,g in enumerate(groups):
            for i in g:
                assert contains(z[k],truth[i]); checks['coarse' if old is None else 'fine']+=1
            if old is not None:
                parent=next(j for j,h in enumerate(old_groups) if g[0] in h)
                z[k]=meet(z[k],old[parent]); checks['meet']+=1
                for i in g: assert contains(z[k],truth[i])
        if groups==coarse:
            for i in range(8):
                v=box(b[i]); gidx=planes[i]
                for k,g in enumerate(groups): v=add(v,mul(box(sum(t[i][j] for j in g)),z[k]))
                v=meet(v,z[gidx]); assert contains(v,truth[i]); checks['probe']+=1
        old,old_groups=z,groups
# General positive direct solver, independent exact reference.
for _ in range(300):
    n=r.randrange(1,9)
    t=[[F(r.randrange(0,4),8*n) for _ in range(n)] for _ in range(n)]
    b=[F(r.randrange(8),4) for _ in range(n)]
    z=solve([[box(v) for v in row] for row in t],[box(v) for v in b])
    for v,x in zip(z,exact(t,b)): assert contains(v,x); checks['schur']+=1
print(checks)
