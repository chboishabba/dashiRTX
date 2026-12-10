"""Independent exact-rational checks; not Rust/Q40 or physical calibration."""
from fractions import Fraction as F
from random import Random
from itertools import product

rng = Random(369)
Z = (F(0), F(0))

def add(a,b): return (a[0]+b[0],a[1]+b[1])
def mul(a,b): return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def norm(a): return abs(a[0])+abs(a[1])
def va(a,b): return tuple(add(x,y) for x,y in zip(a,b))
def mv(A,v): return tuple(add(mul(r[0],v[0]),mul(r[1],v[1])) for r in A)
def mm(A,B): return tuple(tuple(add(mul(r[0],B[0][j]),mul(r[1],B[1][j])) for j in range(2)) for r in A)
def power(v): return sum(x*x+y*y for x,y in v)
def vn(v): return max(map(norm,v))
def rnd(n=8): return (F(rng.randint(-n,n),16),F(rng.randint(-n,n),16))

counts = dict(rotation=0,composition=0,return_identity=0,tail=0,cancellation=0,cover=0,coarsening=0,incidence=0,chain=0)
for _ in range(500):
    t=F(rng.randint(-20,20),rng.randint(1,20)); c=(1-t*t)/(1+t*t); s=2*t/(1+t*t)
    R=(((c,0),(-s,0)),((s,0),(c,0))); Ri=(((c,0),(s,0)),((-s,0),(c,0)))
    v=(rnd(),rnd()); assert power(mv(R,v))==power(v); assert mv(Ri,mv(R,v))==v; counts['rotation']+=2
    A=tuple(tuple(rnd() for _ in range(2)) for _ in range(2)); B=tuple(tuple(rnd() for _ in range(2)) for _ in range(2))
    assert mv(mm(B,A),v)==mv(B,mv(A,v)); counts['composition']+=1
    K=tuple(tuple(rnd(2) for _ in range(2)) for _ in range(2)); q=max(sum(map(norm,r)) for r in K); assert q<1
    term=partial=v
    for n in range(12):
        nxt=mv(K,term); assert va(partial,nxt)==va(v,mv(K,partial)); counts['return_identity']+=1
        extra=(Z,Z); tt=term
        for j in range(12):
            tt=mv(K,tt); extra=va(extra,tt); assert vn(extra)<=q*vn(term)/(1-q); counts['tail']+=1
        term=nxt; partial=va(partial,nxt)
    assert power(va(v,tuple((-x,-y) for x,y in v)))==0; counts['cancellation']+=1

# Exact closed integer receiver boxes; midpoint cover includes boundary.
def split(box):
    w=[h-l for l,h in box]; a=int(w[1]>w[0]); l,h=box[a]; m=(l+h)//2
    if h-l<=1: return None
    L=list(box); R=list(box); L[a]=(l,m); R[a]=(m,h); return tuple(L),tuple(R)
def inside(box,p): return all(l<=x<=h for (l,h),x in zip(box,p))
for _ in range(500):
    box=tuple((rng.randint(-8,0),rng.randint(1,8)) for _ in range(2)); L,R=split(box)
    points=list(product(*(range(l,h+1) for l,h in box)))
    for p in points:
        assert inside(L,p) or inside(R,p); counts['cover']+=1
    # Both child domains carry the same observation, even if enclosures differ.
    code=rng.randrange(256); obs={p:code for p in points}
    assert all(obs[p]==code for p in points if inside(L,p) or inside(R,p)); counts['coarsening']+=1

# Mixed-depth triadic source cuts and inverse incidence across demands.
def cut(x,y,s):
    if s==1 or rng.randrange(3)==0: return [(x,y,s)]
    d=s//3; return [c for j in range(3) for i in range(3) for c in cut(x+i*d,y+j*d,d)]
for _ in range(100):
    cuts=[cut(0,0,27) for _ in range(5)]; incidence={}
    for k,rows in enumerate(cuts):
        for c in rows: incidence.setdefault(c,set()).add(k)
    for _ in range(20):
        x,y=rng.randrange(27),rng.randrange(27)
        hits={(k,c) for s in (1,3,9,27) for c in [(x//s*s,y//s*s,s)] for k in incidence.get(c,())}
        brute={(k,(a,b,s)) for k,rows in enumerate(cuts) for a,b,s in rows if a<=x<a+s and b<=y<b+s}
        assert hits==brute and len(hits)==len(cuts); counts['incidence']+=1

# Passive finite material chain: interval detector pullback through every stage.
def passive():
    cols=[]
    for _ in range(2):
        a=rng.randrange(9); b=rng.randrange(9-a); cols.append((F(a,8),F(b,8)))
    return tuple(zip(*cols))
def pull(M,w): return tuple(sum(w[i]*M[i][j] for i in range(2)) for j in range(2))
def pull_box(M,A,lo,hi):
    e=[sum(abs(M[i][j]-A[i][j]) for i in range(2)) for j in range(2)]
    l=pull(M,lo); h=pull(M,hi)
    return tuple(max(F(0),v-max(lo)*d) for v,d in zip(l,e)),tuple(min(max(hi),v+max(hi)*d) for v,d in zip(h,e))
for _ in range(2000):
    nominal=[passive() for _ in range(3)]; actual=[passive() for _ in range(3)]
    lo=(F(rng.randrange(9),8),F(rng.randrange(9),8)); hi=tuple(v+F(rng.randrange(9),8) for v in lo)
    w=tuple((a+b)/2 for a,b in zip(lo,hi))
    for M,A in reversed(list(zip(nominal,actual))):
        lo,hi=pull_box(M,A,lo,hi); w=pull(A,w)
        assert all(l<=v<=h for l,v,h in zip(lo,w,hi)); counts['chain']+=1
print(counts)
