"""Independent exact finite model of complete hierarchical source cuts."""
from fractions import Fraction as F
from random import Random
from heapq import heappush, heappop
r=Random(369)
def meet(a,b):
    z=max(a[0],b[0]),min(a[1],b[1]);assert z[0]<=z[1];return z
def contains(a,x):return a[0]<=x<=a[1]
def run(k,x,bounds,budget):
    n=len(x);nodes={};total_calls=0
    def term(lo,hi):
        nonlocal total_calls
        total_calls+=1
        # Actual nonnegative pointwise kernel coefficients are known only
        # to this reference, with interval-valued total mass at a node.
        mass=sum(k[lo:hi]);l=min(z[0] for z in bounds[lo:hi]);h=max(z[1] for z in bounds[lo:hi])
        return mass*l,mass*h
    def push(lo,hi,z):
        nodes[lo,hi]=z
        if hi-lo>1 and z[1]>z[0]:heappush(queue,(-(z[1]-z[0]),lo,hi))
    queue=[];total=term(0,n);best=total;push(0,n,total);opens=0;checks=0
    truth=sum(a*b for a,b in zip(k,x));assert contains(best,truth)
    while queue and total_calls+2<=budget and best[0]<best[1]:
        _,lo,hi=heappop(queue);old=nodes.pop((lo,hi));mid=(lo+hi)//2
        a=term(lo,mid);b=term(mid,hi)
        total=total[0]-old[0]+a[0]+b[0],total[1]-old[1]+a[1]+b[1]
        best=meet(best,total);push(lo,mid,a);push(mid,hi,b);opens+=1
        assert contains(best,truth)
        # Complete disjoint source cut and exact endpoint replacement.
        assert sorted(i for lo,hi in nodes for i in range(lo,hi))==list(range(n))
        assert total==tuple(sum(z[i] for z in nodes.values()) for i in range(2))
        checks+=1
    assert total_calls<=budget
    return best,total_calls,opens,checks
checks=0;queries=0;full=0;actual=0;root_only=0
for fixture in range(120):
    n=2**r.randrange(3,7);x=[F(r.randrange(0,21),16) for _ in range(n)]
    # Some uniform fields and full occlusion fixtures must admit at root.
    if fixture%5==0:x=[x[0]]*n
    k=[F(r.randrange(0,8),16*n) for _ in range(n)]
    if fixture%7==0:k=[F(0)]*n
    bounds=[(max(F(0),z-F(r.randrange(3),32)),z+F(r.randrange(3),32)) for z in x]
    if fixture%5==0:bounds=[(z,z) for z in x]
    prior=None
    for budget in (1,3,7,15,31,2*n-1):
        if budget>2*n-1:continue
        z,c,opens,q=run(k,x,bounds,budget);checks+=q;queries+=1
        if prior is not None:assert prior[0]<=z[0]<=z[1]<=prior[1]
        prior=z
        if budget==2*n-1:
            actual+=c;full+=2*n-1
            if c==1:root_only+=1
print(dict(queries=queries,cut_replacements=checks,full_tree_nodes=full,acquired_nodes=actual,root_only=root_only))
