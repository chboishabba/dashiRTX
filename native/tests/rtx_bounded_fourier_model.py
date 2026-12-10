"""Independent Q40 selected-stage and delay model; no Rust/GPU receipt."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import factorial, prod
from random import Random
import mpmath as mp

S = 1 << 40
PI = (3454217652357, 3454217652358)
ZERO = ((0, 0), (0, 0))
ONE = ((S, S), (0, 0))


def div(a, d):
    return a[0]//d, -(-a[1]//d)


def add(a, b):
    return a[0]+b[0], a[1]+b[1]


def neg(a):
    return -a[1], -a[0]


def mul(a, b):
    p = [x*y for x, y in product(a, b)]
    return min(p)//S, -(-max(p)//S)


def widen(a, e):
    return a[0]-e, a[1]+e


def cadd(a, b):
    return add(a[0], b[0]), add(a[1], b[1])


def cmul(a, b):
    return add(mul(a[0], b[0]), neg(mul(a[1], b[1]))), add(mul(a[0], b[1]), mul(a[1], b[0]))


@lru_cache(None)
def root(k, n):
    quadrant, r = divmod((k % n)*4, n)
    if not r:
        c, s = ONE
    else:
        x = div(div(tuple(v*r for v in PI), n), 2)
        xx = mul(x, x)
        c = ct = ONE[0]
        s = st = x
        for j in range(1, 11):
            ct = div(neg(mul(ct, xx)), (2*j-1)*(2*j))
            st = div(neg(mul(st, xx)), (2*j)*(2*j+1))
            c, s = add(c, ct), add(s, st)
        c, s = widen(c, 1), widen(s, 1)
    return [(c,s), (neg(s),c), (neg(c),neg(s)), (s,neg(c))][quadrant]


def selected(x, radices, outputs, inverse=False, budget=10**6):
    n = len(x)
    def gather(base, stride, rs):
        if not rs:
            return [base]
        return [i for j in range(rs[0]) for i in gather(base+j*stride,stride*rs[0],rs[1:])]
    g = gather(0,1,radices)
    stages = []
    span = 1
    for r in radices[::-1]:
        span *= r
        stages.append((span,r))
    states = 0
    @lru_cache(None)
    def rec(level,i):
        nonlocal states
        if states >= budget:
            raise ValueError('budget')
        states += 1
        if not level:
            return x[g[i]]
        span,r = stages[level-1]
        m = span//r
        base,k = i//span*span,i%span
        v = ZERO
        for j in range(r):
            a = rec(level-1,base+j*m+k%m)
            v = cadd(v,cmul(a,root((1 if inverse else -1)*j*k*(n//span),n)))
        return tuple(div(z,n) for z in v) if inverse and span==n else v
    return [rec(len(stages),k) for k in outputs], states


def inside(b, z):
    return all(l <= S*t <= h for (l,h),t in zip(b,(z.real,z.imag)))


def exact_box(r,i):
    return ((r,r),(i,i))


def delay(atoms, indices, depth, origin, step, cn, cd):
    n = 3**depth
    grid = [ZERO]*n
    mass = 0
    for ticks,a in atoms:
        d = ticks-origin
        assert 0 <= d <= (n-1)*step
        q,r = divmod(d,step)
        j = q+(r>step-r)
        grid[j] = cadd(grid[j],cmul(a,root(cn*ticks,cd)))
        mass += sum(max(abs(v) for v in z) for z in a)*abs(d-j*step)
    out,_ = selected(grid,[3]*depth,[(-j)%n for j in indices])
    result = []
    for j,a in zip(indices,out):
        assert cn*n*step+j*cd>0
        v = cmul(a,root(j*origin,n*step))
        phase = div((2*PI[1]*abs(j),)*2,n*step)
        eps = mul(phase,(mass,mass))[1]
        result.append(tuple(widen(z,eps) for z in v))
    return result


def main():
    mp.mp.dps = 80
    rng = Random(369)
    def atan_bounds(x,n):
        a = sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(n))
        b = a+(-1)**n*x**(2*n+1)/(2*n+1)
        return min(a,b),max(a,b)
    l,h = atan_bounds(F(1,5),16)
    p,q = atan_bounds(F(1,239),5)
    assert PI[0] <= S*(16*l-4*q) <= S*(16*h-4*p) <= PI[1]
    assert F(2**22,factorial(22))*S < 1
    count = 0
    max_width = 0
    for n in [1,2,3,4,5,9,16,27,81,243,729,6561]:
        for k in (range(n) if n<1000 else [rng.randrange(n) for _ in range(1000)]):
            z = mp.exp(2j*mp.pi*k/n)
            b = root(k,n)
            # Exact cardinal roots have zero width; high precision oracle has tiny residual.
            if (4*k)%n==0:
                z = [mp.mpc(1),mp.mpc(0,1),mp.mpc(-1),mp.mpc(0,-1)][4*k//n]
            assert inside(b,z)
            max_width = max(max_width,*(h-l for l,h in b))
            count += 1
    transforms = 0
    for rs in [[],[3],[3,3],[3,3,3],[2,3,5],[9,3],[3,9],[3]*4]:
        n = prod(rs)
        for inverse in [False,True]:
            for _ in range(6):
                a = [(rng.randrange(-S,S),rng.randrange(-S,S)) for i in range(n)]
                b = [((r-2,r+3),(i-4,i+5)) for r,i in a]
                ks = sorted(set(rng.randrange(n) for _ in range(min(n,12))))
                vs,_ = selected(b,rs,ks,inverse)
                for k,v in zip(ks,vs):
                    z = sum(mp.mpc(r,i)/S*mp.exp((1 if inverse else -1)*2j*mp.pi*k*j/n) for j,(r,i) in enumerate(a))
                    if inverse:
                        z /= n
                    if n==1:
                        z = mp.mpc(*a[0])/S
                    assert inside(v,z)
                    transforms += 1
    delays = 0
    for _ in range(60):
        origin,step,cn,cd = 17,13,2,7
        atoms = [(rng.randrange(origin,origin+26*step+1),exact_box(rng.randrange(-S,S),rng.randrange(-S,S))) for j in range(15)]
        ks = list(range(-12,13,3))
        for k,v in zip(ks,delay(atoms,ks,3,origin,step,cn,cd)):
            z = sum(mp.mpc(a[0][0],a[1][0])/S*mp.exp(2j*mp.pi*t*(mp.mpf(cn)/cd+mp.mpf(k)/(27*step))) for t,a in atoms)
            assert inside(v,z)
            delays += 1
    assert delay([(0,ONE),(4,ONE)],[0],2,0,4,1,8)==[ZERO]
    try:
        selected([ONE]*9,[3,3],[0],budget=1)
    except ValueError:
        pass
    else:
        raise AssertionError('budget refusal')
    print('Machin and Taylor bounds: passed; roots:',count,'max coordinate width Q40:',max_width)
    print('selected transform outputs:',transforms,'optical delay outputs:',delays,'exact cancellation and budget refusal passed')


if __name__ == '__main__':
    main()
