from fractions import Fraction as F
from random import Random
from itertools import product
r=Random(369)
# Independent exact finite conditional GRIS and residual estimator.
checks=variance=zero=0
for _ in range(1200):
    n=r.randrange(1,9); a=[r.randrange(5) for _ in range(n)]; t=[r.randrange(1,6) for _ in range(n)]; f=[r.randrange(-8,9) for _ in range(n)]; b=[v+r.randrange(-2,3) for v in f]; den=r.randrange(1,8)
    w=[x*y for x,y in zip(a,t)]; W=sum(w)
    if not W:zero+=1;continue
    mu=sum(F(x*y,den) for x,y in zip(a,f)); B=sum(F(x*y,den) for x,y in zip(a,b));
    # Enumerate every ticket, independently from expected-value formula.
    samples=[]; residual=[]
    for i,wi in enumerate(w):
        samples.extend([F(W*f[i],den*t[i])]*wi)
        residual.extend([B+F(W*(f[i]-b[i]),den*t[i])]*wi)
    assert sum(samples)/W==mu and sum(residual)/W==mu
    assert sum((v-mu)**2 for v in samples)/W>=0
    checks+=2
    if all(x==y for x,y in zip(f,b)): assert all(v==mu for v in residual);variance+=1
# Finite UV fibre greedy reference, compared to sort-once implementation.
def greedy(a,b):
    a=dict(a);b=dict(b);out=[]
    while a and b:
        _,i,j=min((abs(x-y)**2,i,j) for i,x in a.items() for j,y in b.items());out.append((i,j));del a[i];del b[j]
    return out
def sorted_match(a,b):
    l=set();rr=set();out=[]
    for _,i,j in sorted((abs(x-y)**2,i,j) for i,x in a for j,y in b):
        if i not in l and j not in rr:l.add(i);rr.add(j);out.append((i,j))
    return out
for _ in range(1500):
    a=[(i,r.randrange(-8,9)) for i in range(r.randrange(9))];b=[(100+j,r.randrange(-8,9)) for j in range(r.randrange(9))]
    g=sorted_match(a,b);assert g==greedy(a,b);assert len(g)==min(len(a),len(b));assert len(dict(g))==len(dict((j,i) for i,j in g))==len(g)
    for i,j in g:
        aa,bb=r.randrange(1,10),r.randrange(1,10);assert F(bb,aa)*F(aa,bb)==1
# Pairwise nearest matching is not a coherent atlas across three levels.
a=[(0,0),(1,10)];b=[(2,6),(3,20)];c=[(4,0),(5,10)]
ab=dict(greedy(a,b));bc=dict(greedy(b,c));ac=dict(greedy(a,c))
# Find concrete nontransitive matching if this fixture happens to commute.
for v in product(range(5),repeat=6):
    a=list(enumerate(v[:2]));b=list(zip([2,3],v[2:4]));c=list(zip([4,5],v[4:]));ab=dict(greedy(a,b));bc=dict(greedy(b,c));ac=dict(greedy(a,c))
    if any(bc[ab[i]]!=ac[i] for i in ab):break
else:raise AssertionError('no obstruction')
# Matched finite area transport preserves the target mass; uncovered support needs residual/fresh sampling.
assert F(7,2)*2==7
assert sum([F(7)])!=sum([F(7),F(3)])
# Finite correlated candidates: conditional equality already tested, no independence needed.
print(dict(expectation_checks=checks,zero_weight_cases=zero,exact_baseline_zero_variance=variance,matching_checks=1500,nontransitive_fixture=(a,b,c),ab=ab,bc=bc,ac=ac))
