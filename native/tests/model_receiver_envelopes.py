"""Independent exact receiver-envelope audit; no native execution."""
from pathlib import Path
from fractions import Fraction as F
from random import Random
from collections import Counter
ns={'__file__':__file__}
exec(Path(__file__).with_name('model_local_refine.py').read_text().split('\nstats=defaultdict(int)')[0],ns)
R,refine,points,add,S=(ns[k] for k in ('Resident','refine','points','add','S'))
def meet(a,b):
    v=max(a[0],b[0]),min(a[1],b[1]);assert v[0]<=v[1];return v
def walk(a,revision,envelopes):
    todo=[(a.p,(0,0),None)];out={}
    while todo:
        p,raw,e=todo.pop();raw=add(raw,a.nodes[p])
        if p in envelopes and envelopes[p][0]==revision:
            v=envelopes[p][1];e=v if e is None else meet(e,v)
        if p in a.kids:todo.extend((q,raw,e) for q in a.kids[p])
        else:out[p]=raw if e is None else meet(raw,e)
    return out
def expanded(patches):
    out={}
    for p,v in patches.items():
        for x in points(p):assert x not in out;out[x]=v
    return out
def oracle(a,p):
    px,py=p;out=F(0)
    for y,row in enumerate(a.grid):
        for x,m in enumerate(row):
            sx=F(a.origin[0]+x)+F(1,2);sy=F(a.origin[1]+y)+F(1,2)
            if any(l<=F((a.z-t)*px+t*sx,a.z)<=h and b<=F((a.z-t)*py+t*sy,a.z)<=u for t,(l,b,h,u) in a.blocks):continue
            out+=F(m*a.z**2*S)/(a.z**2+(sx-px)**2+(sy-py)**2)**2
    return out
r=Random(369);stats=Counter()
for trial in range(36):
    side=r.choice([3,9]);p=(0,0,r.randrange(1,5),r.randrange(1,5));z=2*r.randrange(4,25)
    a=R(p,[[r.randrange(256) for _ in range(side)] for _ in range(side)],(-3,-3),z,[],r.choice([0,S,4*S]),r.choice([1,10,30]))
    envelopes={};rev=(0,0)
    for j in range(3):
        if j==1:a.edit_source(0,0,255-a.grid[0][0]);rev=(1,0)
        if j==2:a.edit_block(0,(z//2,(-2,-2,2,2)));rev=(1,1)
        assert walk(a,rev,envelopes)==walk(a,rev,{})
        stats['revision_checks']+=1
        truth={q:oracle(a,q) for q in points(p)}
        for k in range(2):
            old=walk(a,rev,envelopes);prior=expanded(old)
            if all(h-l<=a.tol for l,h in old.values()):stats['admitted_skips']+=1
            else:
                envelopes.update({q:(rev,v) for q,v in old.items()})
                t,s=refine(a,r.choice([2,9,20,40]));stats['new_tests']+=t;stats['splits']+=s
            out=expanded(walk(a,rev,envelopes));raw=expanded(walk(a,rev,{}))
            assert out.keys()==prior.keys()==truth.keys()
            for q,(l,h) in out.items():
                assert prior[q][0]<=l<=truth[q]<=h<=prior[q][1]
                assert raw[q][0]<=l<=h<=raw[q][1]
                stats['point_checks']+=1;stats['strict_tightening']+=int((l,h)!=raw[q])
            stats['rounds']+=1
# Literal Q40 counterexample and stale negative controls.
a=R((0,0,0,0),[[1]*3 for _ in range(3)],(0,0),2_000_000,[],0,1)
p=a.p;old=walk(a,(0,0),{})[p];assert old==(2,3)
e={p:((0,0),old)};assert refine(a,9)==(9,1)
assert walk(a,(0,0),{})[p]==(0,9) and walk(a,(0,0),e)[p]==(2,3)
a.edit_source(0,0,255);assert walk(a,(1,0),e)==walk(a,(1,0),{})
assert oracle(a,(0,0))>3
for y in range(3):
    for x in range(3):a.edit_source(x,y,1)
e={p:((2,0),(2,3))};a.edit_block(0,(1_000_000,(-1,-1,3,3)))
assert walk(a,(2,1),e)[p]==(0,0)
print(dict(stats));print('literal Q40 raw [0,9], retained [2,3]; both stale revision controls PASS')
# Concrete globally admitted cut with a locally excessive refinable pair.
a=R((0,0,7,0),[[255,0,0],[0,0,0],[0,0,0]],(-3,-3),10,[],S//2,50)
assert all(h-l<=a.tol for l,h in walk(a,(0,0),{}).values())
assert any(v[1]-v[0]>a.tol*c[2]**2//9 and (c[2]>1 or q[:2]!=q[2:]) for q,c,k,v in a.pairs)
print('global-admission/local-quota negative control PASS')
