"""Exact finite control for local replacement of a retained product cut."""
from fractions import Fraction as F
from itertools import product
from random import Random
from collections import defaultdict
from pathlib import Path
# Reuse definitions of the previous resident model without executing its benchmark.
ns={}; exec(Path(__file__).with_name('model_joint_resident.py').read_text().split('stats=defaultdict(int)')[0],ns)
Resident,split,source,kernel,weighted,add,sub,points,S=(ns[k] for k in ('Resident','split','source','kernel','weighted','add','sub','points','S'))
r=Random(369)
def bad(a,i):
    p,c,k,v=a.pairs[i]
    return v[1]-v[0]>a.tol*c[2]**2//a.side**2

def refine(a,budget):
    # The native implementation keeps an ordered queue across updates; this
    # independent model reconstructs it for testing and charges that scan separately.
    todo=[i for i in range(len(a.pairs)) if bad(a,i)]; tests=splits=0
    while todo:
        i=todo.pop(0);p,c,k,v=a.pairs[i];x,y,s=c
        rec=split(p);ps=max(p[2]-p[0],p[3]-p[1]);free=budget-tests
        if rec and free>=2 and (s==1 or ps>=s or free<9):
            a.kids[p]=rec
            for q in rec:a.nodes.setdefault(q,(0,0))
            items=[(q,c) for q in rec]
        elif s>1 and free>=9:
            t=s//3;items=[(p,(x+j*t,y+l*t,t)) for l in range(3) for j in range(3)]
        else:continue
        task=next(j for j,t in enumerate(a.tree) if not t[2] and t[3]==i)
        a.nodes[p]=sub(a.nodes[p],v);a.inc[c].remove(i)
        first=len(a.tree);a.tree[task][2]=list(range(first,first+len(items)))
        for j,(q,d) in enumerate(items):
            kk=kernel(q,source(d,a.origin),a.z,a.blocks);vv=a.value(d,kk)
            ii=i if j==0 else len(a.pairs)
            item=[q,d,kk,vv]
            if j==0:a.pairs[ii]=item
            else:a.pairs.append(item)
            a.tree.append([q,d,[],ii]);a.inc[d].append(ii);a.nodes[q]=add(a.nodes[q],vv)
            if bad(a,ii):todo.append(ii)
        tests+=len(items);splits+=1
    assert tests<=budget
    return tests,splits

def cover(a):
    seen=set()
    for p,c,k,v in a.pairs:
        x,y,s=c
        for px,py in points(p):
            for sx,sy in product(range(x,x+s),range(y,y+s)):
                t=(px,py,sx,sy);assert t not in seen;seen.add(t)
    assert len(seen)==len(list(points(a.p)))*a.side**2
    for i,(p,c,k,v) in enumerate(a.pairs):assert a.inc[c].count(i)==1
    assert sum(map(len,a.inc.values()))==len(a.pairs)
    return len(seen)

stats=defaultdict(int)
for trial in range(60):
    side=r.choice([3,9]);p=(0,0,r.randrange(1,5),r.randrange(1,5));grid=[[r.randrange(256) for _ in range(side)]for _ in range(side)]
    z=2*r.randrange(4,25);a=Resident(p,grid,(-3,-3),z,[(z//2,(-2,-2,0,0))],r.choice([S//2,S,4*S]),r.choice([10,30,70]))
    for j in range(5):
        a.edit_source(r.randrange(side),r.randrange(side),r.randrange(256));x,y=r.randrange(-5,6),r.randrange(-5,6);a.edit_block(0,(z//2,(x,y,x+2,y+2)))
        old=len(a.tree);before=[tuple(v) for v in a.pairs];keep={i for i in range(len(before)) if not bad(a,i)}
        t,s=refine(a,r.choice([0,2,9,18,40]));assert len(a.tree)==old+t
        for i in keep:assert tuple(a.pairs[i])==before[i];stats['preserved_pairs']+=1
        c,n=a.verify(j==4);stats['replay_checks']+=c;stats['quadrature_checks']+=n;stats['partition_entries']+=cover(a);stats['new_tests']+=t;stats['splits']+=s;stats['rounds']+=1;stats['existing_tree_nodes']+=old
# Literal Q40 geometry: a 3x3 source at gap 2,000,000, unit radiance.
p=(0,0,0,0);z=2_000_000
coarse=kernel(p,(0,0,3,3),z,[])
fine=(0,0)
for x,y in product(range(3),repeat=2):fine=add(fine,kernel(p,(x,y,x+1,y+1),z,[]))
assert coarse==(2,3) and fine==(0,9)
print(dict(stats));print('literal Q40 rounding negative control:',coarse,'->',fine)
