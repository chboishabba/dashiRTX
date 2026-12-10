"""Independent exact finite controls; not native or continuum NS acceptance."""
from random import Random
from fractions import Fraction as F
from math import isqrt
import sympy as s


def prefix(n,shift,e):
    t=e-shift
    return 0 if t<=0 else 2*min(n,isqrt(t-1))+1


def run():
    rng=Random(369); checks=0; folds=0; seams=0
    for _ in range(200):
        n=rng.randrange(0,129); a=rng.randrange(-20,21); b=rng.randrange(-20,21)
        edges=sorted(set([-21,n*n+22]+[rng.randrange(-20,n*n+22) for _ in range(40)]))
        old=[]; new=[]
        for l,h in zip(edges,edges[1:]):
            p=prefix(n,a,h)-prefix(n,a,l); q=prefix(n,b,h)-prefix(n,b,l)
            assert p==sum(l<=x*x+a<h for x in range(-n,n+1))
            assert q==sum(l<=x*x+b<h for x in range(-n,n+1)); checks+=2; folds+=1
            old.append(p);new.append(q)
        assert sum(old)==sum(new)==2*n+1; checks+=1
        assert sum(y-x for x,y in zip(old,new))==0; checks+=1
    for _ in range(200):
        n=81; u=[rng.randrange(100) for _ in range(n)]; flux=[x*x//200 for x in u]
        v=[u[i]+flux[i-1]-flux[i] for i in range(n)]
        assert min(v)>=0 and sum(v)==sum(u);checks+=1
        for k in (3,9,27,81):
            for a in range(0,n,k):
                assert sum(v[a:a+k])==sum(u[a:a+k])+flux[a-1]-flux[a+k-1]; checks+=1; seams+=1
                w=u[a:a+k];assert k*sum(x*x for x in w)-sum(w)**2==sum((x-y)**2 for i,x in enumerate(w) for y in w[i+1:]);checks+=1
    x,y,z=s.symbols('x y z');assert s.expand(3*(x*x+y*y+z*z)-(x+y+z)**2-((x-y)**2+(y-z)**2+(z-x)**2))==0;checks+=1
    for _ in range(2000):
        d=rng.randrange(1,1<<40); n=rng.randrange(d+1); scale=1<<40
        lo=isqrt((n*scale*scale)//d); hi=lo+(lo*lo*d!=n*scale*scale)
        assert lo*lo*d<=n*scale*scale<=hi*hi*d;checks+=1
    print(dict(assertions=checks,fold_bins=folds,coarse_seams=seams,sqrt_enclosures=2000))
    n=1_000_000; edges=[0,1,100,10000,1000000,n*n+1]
    print('selected bins', [prefix(n,0,h)-prefix(n,0,l) for l,h in zip(edges,edges[1:])])

if __name__=='__main__':run()
