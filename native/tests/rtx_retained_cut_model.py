"""Independent finite integer model: retained complete source cuts, not Rust."""
from random import Random
r = Random(369)
N = 32
# Stable dyadic node IDs; geometry mass and field hulls vary independently.
span = {1: (0, N)}
for i in range(1, N):
    a, b = span[i]; m = (a+b)//2
    span[2*i], span[2*i+1] = (a,m),(m,b)

def meet(a,b):
    z = max(a[0],b[0]), min(a[1],b[1]); assert z[0]<=z[1]; return z

def add(a,b): return a[0]+b[0],a[1]+b[1]
def replace(total,old,new): return total[0]-old[0]+new[0],total[1]-old[1]+new[1]
def width(z): return z[1]-z[0]

class Cut:
    def __init__(self): self.active={}; self.best=None; self.rev=-1; self.total=(0,0)
    def query(self,k,bounds,opened,rev,dirty,budget):
        visits=checks=refreshes=restarts=0
        def hull(i):
            a,b=span[i]; return min(z[0] for z in bounds[a:b]),max(z[1] for z in bounds[a:b])
        def term(i):
            nonlocal visits
            visits+=1; a,b=span[i]; h=hull(i); mass=sum(k[a:b]); return ((mass*h[0],mass*h[1]),h,i in opened)
        prior=self.best if self.rev==rev else None
        changed=[]
        for i,(z,h,children) in self.active.items():
            checks+=1; a,b=span[i]; fresh=h!=hull(i) or any(a<=j<b for j in dirty)
            if fresh or children!=(i in opened): changed.append((i,fresh))
        if not self.active or sum(f for _,f in changed)>budget:
            restarts=int(bool(self.active)); self.active={1:term(1)}; self.total=self.active[1][0]
        else:
            for i,fresh in changed:
                old=self.active[i]; new=term(i) if fresh else (old[0],old[1],i in opened)
                refreshes+=fresh; self.total=replace(self.total,old[0],new[0]); self.active[i]=new
        self.rev=rev; self.best=self.total if prior is None else meet(prior,self.total)
        while width(self.best)>0 and 2*len(self.active)+1<=budget and visits+2<=budget:
            q=[(width(z),i) for i,(z,_,op) in self.active.items() if op and width(z)>0]
            if not q: break
            _,i=max(q); old=self.active.pop(i)[0]; a,b=term(2*i),term(2*i+1)
            self.active[2*i]=a; self.active[2*i+1]=b
            self.total=replace(self.total,old,add(a[0],b[0])); self.best=meet(self.best,self.total)
        assert visits<=budget
        assert sorted(j for i in self.active for j in range(*span[i]))==list(range(N))
        assert self.total==tuple(sum(v[0][i] for v in self.active.values()) for i in range(2))
        return self.best,visits,checks,refreshes,restarts

counts=dict(queries=0,progressive_nodes=0,cold_nodes=0,stable_zero=0,revision_queries=0,refreshes=0,restarts=0)
for case in range(150):
    k=[r.randrange(9) for _ in range(N)]; x=[r.randrange(30) for _ in range(N)]
    bounds=[(max(0,v-r.randrange(6)),v+r.randrange(6)) for v in x]
    opened=set(range(1,N)); c=Cut(); prior=None
    for budget in (1,3,7,15,31,63):
        z,n,_,_,_=c.query(k,bounds,opened,0,set(),budget)
        cold,cn,_,_,_=Cut().query(k,bounds,opened,0,set(),budget)
        assert z==cold
        assert z[0]<=sum(a*b for a,b in zip(k,x))<=z[1]
        if prior is not None: assert prior[0]<=z[0]<=z[1]<=prior[1]
        prior=z;counts['queries']+=1;counts['progressive_nodes']+=n;counts['cold_nodes']+=cn
        same,nn,_,_,_=c.query(k,bounds,opened,0,set(),budget);assert same==z and nn==0
        counts['stable_zero']+=1
    # Same-physical-revision local narrowing must preserve old meet.
    for j in range(0,N,3): bounds[j]=(x[j],x[j])
    z,n,_,f,re=c.query(k,bounds,opened,0,set(),7)
    assert prior[0]<=z[0]<=z[1]<=prior[1]
    assert z[0]<=sum(a*b for a,b in zip(k,x))<=z[1]
    counts['refreshes']+=f;counts['restarts']+=re
    # Physical revisions can change the answer outside the old best.
    for rev in range(1,9):
        dirty=set(r.sample(range(N),r.randrange(1,N+1)))
        for j in dirty: k[j]=r.randrange(9)
        j=r.randrange(N); x[j]=r.randrange(30); bounds[j]=(x[j],x[j]+2)
        z,n,_,f,re=c.query(k,bounds,opened,rev,dirty,r.choice([1,3,7,15,31,63]))
        assert z[0]<=sum(a*b for a,b in zip(k,x))<=z[1]
        counts['revision_queries']+=1;counts['refreshes']+=f;counts['restarts']+=re
# A root with unchanged hull can become openable; no reevaluation of root needed.
k=[1]*N;x=list(range(N));b=[(v,v) for v in x];c=Cut()
z,n,_,_,_=c.query(k,b,set(),0,set(),1);assert n==1
z,n,_,f,_=c.query(k,b,{1},0,set(),3);assert n==2 and f==0
assert z[0]<=sum(x)<=z[1]
print(counts)
