"""Independent Q40 interval Fresnel model; not native or calibrated data."""
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
from math import isqrt
from itertools import product

S = 1 << 40
getcontext().prec = 75


def ceil(n, d):
    return -(-n // d)


def point(x):
    x = F(x) * S
    return x.numerator // x.denominator, ceil(x.numerator, x.denominator)


def add(a, b):
    return a[0]+b[0], a[1]+b[1]


def sub(a, b):
    return a[0]-b[1], a[1]-b[0]


def mul(a, b):
    t = [x*y for x, y in product(a, b)]
    return min(t)//S, ceil(max(t), S)


def div(a, b):
    assert b[0] > 0
    p = [F(x*S,y) for x,y in product(a,b)]
    l,h = min(p),max(p)
    return l.numerator//l.denominator, ceil(h.numerator,h.denominator)


def square(a):
    l,h = a
    lo = 0 if l <= 0 <= h else min(l*l,h*h)
    return lo//S, ceil(max(l*l,h*h),S)


def sqrt(a):
    assert a[0] >= 0
    l,h = (isqrt(x*S) for x in a)
    return l,h+(h*h != a[1]*S)


def clip(a, lo=0, hi=S):
    b = max(a[0],lo),min(a[1],hi)
    assert b[0] <= b[1]
    return b


ONE = point(1)


def interface(ni, nt, ci):
    st2 = mul(square(div(ni,nt)),clip(sub(ONE,square(ci))))
    a = mul(ni,ci),mul(nt,ci)
    if st2[1] <= S:
        ct = sqrt(clip(sub(ONE,st2)))
        b = mul(nt,ct),mul(ni,ct)
        out = []
        for x,y in zip(a,b):
            r = clip(div(sub(x,y),add(x,y)),-S,S)
            rp = clip(square(r))
            tp = clip(sub(ONE,rp))
            out.append((r,point(0),rp,tp,sqrt(tp)))
        return 'P',out
    if st2[0] > S:
        k = sqrt(sub(st2,ONE))
        b = mul(nt,k),mul(ni,k)
        out = []
        for x,y in zip(a,b):
            xx,yy = square(x),square(y)
            den = add(xx,yy)
            p = mul(x,y)
            out.append((clip(div(sub(xx,yy),den),-S,S),
                        clip(div((-2*p[1],-2*p[0]),den),-S,S),ONE,point(0),point(0)))
        return 'T',out
    return 'refuse',[]


def dec(f):
    return D(f.numerator)/D(f.denominator)


def reference(ni,nt,ci):
    st2 = (ni/nt)**2*(1-ci**2)
    a = ni*ci,nt*ci
    if st2 <= 1:
        ct = (1-st2).sqrt()
        b = nt*ct,ni*ct
        return 'P',[(r,D(0),r*r,1-r*r,(1-r*r).sqrt()) for x,y in zip(a,b) for r in [(x-y)/(x+y)]]
    k = (st2-1).sqrt()
    b = nt*k,ni*k
    return 'T',[((x*x-y*y)/(x*x+y*y),-2*x*y/(x*x+y*y),D(1),D(0),D(0)) for x,y in zip(a,b)]


def run():
    checks = prop = tir = refused = 0
    for ni,nt,ci in product([F(1),F(5,4),F(3,2),F(2),F(5,2)],
                            [F(1),F(4,3),F(3,2),F(2)],
                            [F(x,100) for x in range(1,101)]):
        regime, bounds = interface(point(ni),point(nt),point(ci))
        if regime == 'refuse':
            refused += 1
            continue
        expected, values = reference(dec(ni),dec(nt),dec(ci))
        assert regime == expected
        prop += regime == 'P'
        tir += regime == 'T'
        for row,ref in zip(bounds,values):
            for (l,h),v in zip(row,ref):
                assert D(l)/S-D('1e-65') <= v <= D(h)/S+D('1e-65')
                checks += 1
    assert interface(point(F(3,2)),point(1),(S//2,S))[0] == 'refuse'
    return dict(propagating=prop,total_internal=tir,critical_refusals=refused,
                enclosure_checks=checks,wide_critical_refusal=1)


if __name__ == '__main__':
    print(run())
