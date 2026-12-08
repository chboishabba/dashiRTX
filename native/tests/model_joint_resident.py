"""Independent fixed-cut resident control, using exact integer/Fraction arithmetic.
Tests the native algorithm's geometry and update invariants, not Rust execution.
"""
from fractions import Fraction as F
from random import Random
from itertools import product
from collections import defaultdict
S=1<<40
r=Random(369)
def split(p):
    a,b,c,d=p
    if a==c and b==d:return None
    if c-a>=d-b:
        m=(a+c)//2;return (a,b,m,d),(m+1,b,c,d)
    m=(b+d)//2;return (a,b,c,m),(a,m+1,c,d)
def points(p):return product(range(p[0],p[2]+1),range(p[1],p[3]+1))
def add(a,b):return a[0]+b[0],a[1]+b[1]
def sub(a,b):return a[0]-b[0],a[1]-b[1]
def source(c,origin):
    x,y,s=c;ox,oy=origin;return ox+x,oy+y,ox+x+s,oy+y+s
def footprint(p,s,z,b):
    t,rect=b;q=z-t
    lo=tuple(q*p[i]+t*s[i] for i in range(2));hi=tuple(q*p[i+2]+t*s[i+2] for i in range(2))
    hit=all(hi[i]>=z*rect[i] and lo[i]<=z*rect[i+2] for i in range(2))
    full=all(lo[i]>=z*rect[i] and hi[i]<=z*rect[i+2] for i in range(2))
    return hit,full
def kernel(p,s,z,blocks):
    hits=[footprint(p,s,z,b) for b in blocks]
    if any(f for _,f in hits):return (0,0)
    near=z*z;far=z*z
    for i in range(2):
        a=s[i]-p[i+2];b=s[i+2]-p[i];near+=0 if a<=0<=b else min(a*a,b*b);far+=max(a*a,b*b)
    num=(s[2]-s[0])*(s[3]-s[1])*z*z*S
    return (0 if any(h for h,_ in hits) else num//far**2,-(-num//near**2))
def weighted(k,m,c):
    n=c[2]**2;return k[0]*m//n,-(-k[1]*m//n)
class Resident:
    def __init__(self,p,grid,origin,z,blocks,tol,budget):
        self.p=p;self.grid=grid;self.origin=origin;self.z=z;self.blocks=blocks;self.tol=tol;self.side=len(grid)
        self.cache={};self.pairs=[];self.tree=[];self.nodes={p:(0,0)};self.kids={};self.inc=defaultdict(list)
        root=(0,0,self.side);self.tree.append([p,root,[],None]);pending=[0]
        while pending:
            i=pending.pop();P,c,_,_=self.tree[i];k=kernel(P,source(c,origin),z,blocks);v=self.value(c,k)
            if v[1]-v[0]>tol*c[2]**2//self.side**2:
                rec=split(P);s=c[2];ps=max(P[2]-P[0],P[3]-P[1]);free=budget-len(self.tree)
                if rec and free>=2 and (s==1 or ps>=s or free<9):
                    self.kids[P]=rec
                    for q in rec:self.nodes.setdefault(q,(0,0))
                    self.children(i,[(q,c) for q in rec],pending);continue
                if s>1 and free>=9:
                    x,y,s=c;t=s//3;self.children(i,[(P,(x+a*t,y+b*t,t)) for b in range(3) for a in range(3)],pending);continue
            j=len(self.pairs);self.tree[i][3]=j;self.pairs.append([P,c,k,v]);self.inc[c].append(j);self.nodes[P]=add(self.nodes[P],v)
        assert len(self.tree)<=budget
    def children(self,i,items,pending):
        start=len(self.tree);ids=list(range(start,start+len(items)));self.tree[i][2]=ids
        self.tree.extend([p,c,[],None] for p,c in items);pending.extend(reversed(ids))
    def mass(self,c):
        x,y,s=c;return sum(sum(row[x:x+s]) for row in self.grid[y:y+s])
    def value(self,c,k):
        if k[1]==0:return (0,0)
        if c not in self.cache:self.cache[c]=self.mass(c)
        return weighted(k,self.cache[c],c)
    def replace(self,i,k,v):
        P,c,_,old=self.pairs[i];self.nodes[P]=add(sub(self.nodes[P],old),v);self.pairs[i]=[P,c,k,v]
    def edit_source(self,x,y,new):
        old=self.grid[y][x];self.grid[y][x]=new;side=1;seen=0
        while side<=self.side:
            c=(x//side*side,y//side*side,side)
            if c in self.cache:self.cache[c]+=new-old
            for i in self.inc[c]:
                seen+=1;P,c,k,v=self.pairs[i]
                if k[1]:self.replace(i,k,self.value(c,k))
            side*=3
        return seen
    def edit_block(self,slot,new):
        old=self.blocks[slot] if slot<len(self.blocks) else None
        if old is None:self.blocks.append(new)
        elif new is None:self.blocks.pop(slot)
        else:self.blocks[slot]=new
        choices=[b for b in (old,new) if b is not None]
        scan={i for i,(p,c,k,v) in enumerate(self.pairs) if any(footprint(p,source(c,self.origin),self.z,b)[0] for b in choices)}
        pending=[0];seen=set();visits=pruned=0
        while pending:
            i=pending.pop();visits+=1;p,c,kids,j=self.tree[i]
            if not any(footprint(p,source(c,self.origin),self.z,b)[0] for b in choices):pruned+=1;continue
            if kids:pending.extend(kids);continue
            seen.add(j);k=kernel(p,source(c,self.origin),self.z,self.blocks)
            self.replace(j,k,self.value(c,k))
        assert seen==scan
        return visits,pruned,len(seen)
    def verify(self,quadrature=False):
        # Full replay on SAME fixed cut, not a freshly chosen adaptive cut.
        totals={p:(0,0) for p in self.nodes};checks=0;reopened=0
        for p,c,k,v in self.pairs:
            kk=kernel(p,source(c,self.origin),self.z,self.blocks);vv=weighted(kk,self.mass(c),c)
            assert (k,v)==(kk,vv);totals[p]=add(totals[p],vv);checks+=1
        assert totals==self.nodes
        for c,m in self.cache.items():assert m==self.mass(c)
        count=0
        if quadrature:
            # Independently evaluate all source centre samples at every receiver.
            pending=[(self.p,(0,0))];seen=set()
            while pending:
                p,v=pending.pop();v=add(v,totals[p])
                if p in self.kids:pending.extend((q,v) for q in self.kids[p]);continue
                for px,py in points(p):
                    assert (px,py) not in seen;seen.add((px,py));actual=F(0)
                    for y,row in enumerate(self.grid):
                        for x,m in enumerate(row):
                            sx=F(self.origin[0]+x)+F(1,2);sy=F(self.origin[1]+y)+F(1,2)
                            if any(a<=F((self.z-t)*px+t*sx,self.z)<=c and b<=F((self.z-t)*py+t*sy,self.z)<=d for t,(a,b,c,d) in self.blocks):continue
                            actual+=F(m*self.z**2*S)/(self.z**2+(sx-px)**2+(sy-py)**2)**2
                    assert v[0]<=actual<=v[1];count+=1
            assert seen==set(points(self.p))
        return checks,count
stats=defaultdict(int)
for trial in range(72):
    side=r.choice([3,9]);p=(-3,-2,r.randrange(1,5),r.randrange(1,5));origin=(-4,-4);z=r.randrange(10,40)
    grid=[[r.randrange(256) for _ in range(side)] for _ in range(side)]
    a=Resident(p,grid,origin,z,[(z//2,(-2,-2,0,0))],r.choice([0,S,8*S]),r.choice([20,100,400]))
    for j in range(12):
        if j%2==0:
            stats['source_edits']+=1;stats['source_affected']+=a.edit_source(r.randrange(side),r.randrange(side),r.randrange(256));stats['source_full_pairs']+=len(a.pairs)
        else:
            if j==3 and a.blocks:new=None;slot=0
            else:
                x=r.randrange(-15,16);y=r.randrange(-15,16);new=(r.randrange(1,z),(x,y,x+r.randrange(1,5),y+r.randrange(1,5)));slot=0
            v,pr,af=a.edit_block(slot,new);stats['blocker_edits']+=1;stats['support_visits']+=v;stats['full_tree_nodes']+=len(a.tree);stats['pruned_subtrees']+=pr;stats['blocker_affected']+=af;stats['blocker_full_pairs']+=len(a.pairs)
        checks,n=a.verify(quadrature=j in (0,11));stats['pair_replay_checks']+=checks;stats['quadrature_checks']+=n
# Critical zero-dependency path: source edit while blocked, then remove blocker.
a=Resident((0,0,0,0),[[0]*3 for _ in range(3)],(-1,-1),10,[(5,(-10,-10,10,10))],0,1)
assert not a.cache and a.pairs[0][3]==(0,0)
a.edit_source(0,0,255);assert not a.cache and a.pairs[0][3]==(0,0)
a.edit_block(0,None);assert a.pairs[0][3][0]>0;a.verify(True)
a.edit_source(0,0,0);assert a.pairs[0][3]==(0,0);a.verify(True)
# Exhaustive finite support exclusion for weighted endpoints in a translated 1D slice.
for p0,p1,s0,s1 in product(range(4),repeat=4):
    if p0>p1 or s0>s1:continue
    for z in range(2,6):
        for t in range(1,z):
            lo=(z-t)*p0+t*s0;hi=(z-t)*p1+t*s1
            for x in range(p0,p1+1):
                for y in range(s0,s1+1):
                    q=(z-t)*x+t*y;assert lo<=q<=hi;stats['projection_checks']+=1
print(dict(stats));print('zero-blocked-edit-reopen: PASS')
# Fixed physical scene (receiver [0,1]^2, source [0,9]^2, gap 100,
# constant radiance 100). Only integer coordinate units and sample density
# change. The source integral is invariant under common spatial scaling.
root=None
for n in (16,64,256,1024,4096):
    u=n-1;p=(0,0,u,u);s=(0,0,9*u,9*u);z=100*u
    k=kernel(p,s,z,[]);v=weighted(k,8100,(0,0,9))
    if root is None:root=v
    assert v==root and v[1]-v[0]<=v[0]//20
    print(dict(fixed_scene_samples=n*n,pair_tests=1,source_reads=1,patches=1,relative_width=float(F(v[1]-v[0],v[0]))))
