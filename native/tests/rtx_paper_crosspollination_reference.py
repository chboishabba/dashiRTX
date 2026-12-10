"""Exact independent finite controls, not a native or paper reproduction."""
from fractions import Fraction as F
from random import Random
from bisect import bisect_right
import sympy as S


def pull(a, b, l, h):
    if a == b:
        return (F(0), F(1)) if l <= a < h else None
    lo, hi = sorted((F(l-a, b-a), F(h-a, b-a)))
    lo, hi = max(F(0), lo), min(F(1), hi)
    return (lo, hi) if lo < hi else None


def bracket(x, q):
    z = x*q
    return z.numerator//z.denominator, -(-z.numerator//z.denominator)


def joint(a, b, q):
    if a is None or b is None:
        return 0, (0, 0)
    x = max(F(0), min(a[1], b[1])-max(a[0], b[0]))
    al, ah, bl, bh = [bracket(v, q) for v in (*a, *b)]
    return x, (max(0, min(ah[0], bh[0])-max(al[1], bl[1])),
               max(0, min(ah[1], bh[1])-max(al[0], bl[0])))


def run():
    rng = Random(369)
    checks = dict(joint=0, support=0, reflux=0, deposit=0, reservoir=0, wave=0)
    for _ in range(1000):
        a,b,c,d = [rng.randrange(-20,21) for _ in range(4)]
        l,h = sorted(rng.sample(range(-25,26),2))
        j,k = sorted(rng.sample(range(-25,26),2))
        q=1024; w=rng.randrange(101)
        x,(lo,hi)=joint(pull(a,b,l,h),pull(c,d,j,k),q)
        assert F(w*lo,q)<=w*x<=F(w*hi,q)
        checks['joint']+=1
        edges=sorted(rng.sample(range(-25,26),10)); dirty=set()
        for x,y in [(a,b),(c,d)]:
            start=max(0,bisect_right(edges,min(x,y))-1)
            end=min(len(edges)-1,bisect_right(edges,max(x,y)))
            dirty.update(range(start,end))
        for i,(l,h) in enumerate(zip(edges,edges[1:])):
            old=pull(a,b,l,h); new=pull(c,d,l,h)
            if old!=new and (old is not None or new is not None):
                assert i in dirty
            checks['support']+=1
    for _ in range(100):
        u=[rng.randrange(100) for _ in range(81)]; old=u[:]
        n=rng.randrange(1,20); sums=[0]*81
        for _ in range(n):
            f=[x*x//200 for x in u]
            sums=[a+b for a,b in zip(sums,f)]
            u=[x+f[i-1]-f[i] for i,x in enumerate(u)]
        for block in (3,9,27,81):
            mass=[sum(old[j:j+block]) for j in range(0,81,block)]
            final=[sum(u[j:j+block]) for j in range(0,81,block)]
            flux=sums[block-1::block]; proposal=[rng.randrange(10) for _ in mass]
            pred=[m+proposal[i-1]-proposal[i] for i,m in enumerate(mass)]
            assert [m+flux[i-1]-flux[i] for i,m in enumerate(mass)]==final
            assert [m+flux[i-1]-proposal[i-1]-flux[i]+proposal[i] for i,m in enumerate(pred)]==final
            checks['reflux']+=2
    for _ in range(500):
        den=81; out=[[0]*4 for _ in range(27)]; total=[0]*4
        for _ in range(10):
            q=[rng.randrange(100)]+[rng.randrange(-100,101) for _ in range(3)]
            a,b=sorted(rng.sample(range(den+1),2)); weights=[a,b-a,den-b]
            for i,x in zip(rng.sample(range(27),3),weights):
                for k in range(4):out[i][k]+=x*q[k]
            total=[x+y for x,y in zip(total,q)]
        assert [sum(x[k] for x in out) for k in range(4)]==[den*x for x in total]
        checks['deposit']+=1
        factors=[rng.randrange(1,5) for _ in range(4)]
        targets=[rng.randrange(20)+1 for _ in factors]
        values=[rng.randrange(-10,11) for _ in factors]
        W=sum(t*f for t,f in zip(targets,factors))
        assert sum(F(t*f,W)*F(W*v,t) for t,f,v in zip(targets,factors,values))==sum(f*v for f,v in zip(factors,values))
        checks['reservoir']+=1
    x,c,k,t,s,a,b,da,db=S.symbols('x c k t s a b da db')
    drift=lambda x,c,k,t:(x+2*t*c+t*t*k,c+t*k)
    X,C=drift(x,c,k,t)
    assert S.expand(X*k-C*C-(x*k-c*c))==0;checks['wave']+=1
    assert all(S.expand(i-j)==0 for i,j in zip(drift(X,C,k,s),drift(x,c,k,s+t)));checks['wave']+=1
    assert S.expand((a+da)**2+(b+db)**2-a*a-b*b-2*(a*da+b*db)-da*da-db*db)==0;checks['wave']+=1
    print(checks, 'total', sum(checks.values()))


if __name__=='__main__':run()
