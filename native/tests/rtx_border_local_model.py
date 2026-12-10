"""Independent exact and outward Q40 model, no native or continuum acceptance."""
from fractions import Fraction as F
from random import Random
from math import ceil, floor
S=1<<40
rng=Random(369)

def inv(t):
    n=len(t); a=[[F(i==j)-t[i][j] for j in range(n)]+[F(i==j) for j in range(n)] for i in range(n)]
    for k in range(n):
        p=a[k][k]; a[k]=[z/p for z in a[k]]
        for i in range(n):
            if i!=k:
                w=a[i][k];a[i]=[z-w*v for z,v in zip(a[i],a[k])]
    return [r[n:] for r in a]

def box(x): return floor(F(x)*S),ceil(F(x)*S)
def add(a,b): return a[0]+b[0],a[1]+b[1]
def sub(a,b): return a[0]-b[1],a[1]-b[0]
def mul(a,b):
    p=[x*y for x in a for y in b];return min(p)//S,-(-max(p)//S)
def div(a,b):
    if b[0]<=0: raise ValueError('pivot')
    p=[F(x*S,y) for x in a for y in b];return floor(min(p)),ceil(max(p))
def meet(a,b):
    z=max(a[0],b[0]),min(a[1],b[1]);assert z[0]<=z[1];return z
def contain(z,x): return F(z[0],S)<=x<=F(z[1],S)
def positive(a,diag=False): return meet(a,(S if diag else 0,10**100))
def dot(a,b):
    z=(0,0)
    for x,y in zip(a,b): z=add(z,mul(x,y))
    return z

def cold(t):
    n=len(t);a=[row[:] for row in t];v=[[box(i==j) for j in range(n)] for i in range(n)]
    for k in range(n):
        p=sub(box(1),a[k][k]);v[k]=[div(x,p) for x in v[k]]
        for j in range(k+1,n): a[k][j]=div(a[k][j],p)
        for i in range(k+1,n):
            w=a[i][k]
            for j in range(k+1,n): a[i][j]=add(a[i][j],mul(w,a[k][j]))
            for j in range(n): v[i][j]=add(v[i][j],mul(w,v[k][j]))
    for i in reversed(range(n)):
        for k in range(i+1,n):
            for j in range(n): v[i][j]=add(v[i][j],mul(a[i][k],v[k][j]))
    return [[positive(x,i==j) for j,x in enumerate(row)] for i,row in enumerate(v)]

def border(r,t,p):
    n=len(r);o=[i for i in range(n) if i!=p];u=[i if i<p else i+1 for i in o];f=[p,p+1];m=len(o)
    c=[[positive(sub(r[i][j],div(mul(r[i][p],r[p][j]),r[p][p])),i==j) for j in o] for i in o]
    a=[[dot(c[i],[t[j][k] for j in u]) for k in f] for i in range(m)]
    b=[[dot([t[k][j] for j in u],[c[i][l] for i in range(m)]) for l in range(m)] for k in f]
    e=[[add(t[i][j],dot([t[i][k] for k in u],[a[k][l] for k in range(m)])) for l,j in enumerate(f)] for i in f]
    d0=sub(box(1),e[0][0]);d1=sub(box(1),e[1][1])
    if min(d0[0],d1[0])<=0: raise ValueError('diag')
    det=sub(mul(d0,d1),mul(e[0][1],e[1][0]))
    z=[[positive(div(d1,det),True),div(e[0][1],det)],[div(e[1][0],det),positive(div(d0,det),True)]]
    az=[[dot(a[i],[z[k][j] for k in range(2)]) for j in range(2)] for i in range(m)]
    zb=[[dot(z[i],[b[k][j] for k in range(2)]) for j in range(m)] for i in range(2)]
    out=[[box(0) for _ in range(n+1)] for _ in range(n+1)]
    for i,x in enumerate(u):
        for j,y in enumerate(u):out[x][y]=positive(add(c[i][j],dot(az[i],[b[k][j] for k in range(2)])),i==j)
        for j,y in enumerate(f):out[x][y]=az[i][j];out[y][x]=zb[j][i]
    for i,x in enumerate(f):
        for j,y in enumerate(f):out[x][y]=z[i][j]
    return out

def sample(t,which):
    return [[F(v[which] if which is not None else rng.randint(*v),S) for v in row] for row in t]
counts=dict(cold_entries=0,border_entries=0,borders=0,refusals=0,local_points=0,unchanged_points=0,meets=0)
for trial in range(100):
    n=2;t=[[box(F(rng.randrange(0,5),64)) for _ in range(n)] for _ in range(n)]
    r=cold(t)
    for step in range(5):
        n=len(t);p=rng.randrange(n);old=[i for i in range(n) if i!=p];new=[i if i<p else i+1 for i in old]
        tt=[[ (0,S*rng.randrange(0,4)//(16*(n+1))) for _ in range(n+1)] for _ in range(n+1)]
        for i,x in zip(old,new):
            for j,y in zip(old,new):tt[x][y]=t[i][j]
        try:
            rr=border(r,tt,p);counts['borders']+=1
        except ValueError:
            rr=cold(tt);counts['refusals']+=1
        for which in [0,1,None]:
            exact=inv(sample(tt,which))
            for i,row in enumerate(rr):
                for j,z in enumerate(row):assert contain(z,exact[i][j]);counts['border_entries']+=1
        cr=cold(tt)
        exact=inv(sample(tt,None))
        for i,row in enumerate(cr):
            for j,z in enumerate(row):assert contain(z,exact[i][j]);counts['cold_entries']+=1
        t,r=tt,rr
# Same scene pointwise comparison using finite exact positive transport.
for trial in range(100):
    n=12;plane=[i//6 for i in range(n)]
    t=[[F(rng.randrange(0,5),64) if plane[i]!=plane[j] else F(0) for j in range(n)] for i in range(n)]
    e=[F(1),F(1,4)];truth=[sum(x*e[plane[j]] for j,x in enumerate(row)) for row in inv(t)]
    groups=[list(range(6)),list(range(6,12))]
    def coefficient(g,h):
        mass=[sum(t[i][j] for j in h) for i in g];return box(min(mass))[0],box(max(mass))[1]
    coarse=cold([[coefficient(g,h) for h in groups] for g in groups]);fields=[dot(row,[box(e[plane[g[0]]]) for g in groups]) for row in coarse]
    for step in range(10):
        p=rng.choice([i for i,g in enumerate(groups) if len(g)>1]);g=groups[p];mid=len(g)//2
        before=fields[:];old=groups[:];kids=[g[:mid],g[mid:]];z=[]
        for k in kids:
            prior=fields[p];val=add(box(e[plane[k[0]]]),dot([coefficient(k,h) for h in groups],fields));val=meet(val,prior);counts['meets']+=1
            for i in k:assert contain(val,truth[i]);counts['local_points']+=1
            z.append(val)
        fields[p:p+1]=z;groups[p:p+1]=kids
        for i,h in enumerate(old):
            if i==p:continue
            j=i if i<p else i+1;assert fields[j]==before[i]
            for k in h:assert contain(fields[j],truth[k]);counts['unchanged_points']+=1
print(counts)
