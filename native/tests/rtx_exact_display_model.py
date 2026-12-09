"""Independent exact-integer display and coherent-box checks. No native receipt."""
from bisect import bisect_right
from fractions import Fraction as F
from itertools import product
from random import Random

S = 1 << 40
M = (((25662, -12173, -3948), 7918),
     ((-851781, 1648619, 36519), 878810),
     ((705, -2585, 13395), 12673))


def above(x, j):
    """Compare the clipped sRGB encoding to (j+1/2)/255 exactly."""
    x = min(F(1), max(F(0), x))
    t = F(2*j+1, 510)
    if x <= F(31308, 10**7):
        return F(323, 25)*x >= t
    return x**5 >= ((t+F(11, 200))/F(211, 200))**12


def reference(x):
    l, h = 0, 255
    while l < h:
        j = (l+h)//2
        if above(x, j):
            l = j+1
        else:
            h = j
    return l


def cuts():
    result = []
    for j in range(255):
        l, h = 0, S
        while l < h:
            m = (l+h)//2
            if above(F(m, S), j):
                h = m
            else:
                l = m+1
        result.append(l)
    return result


T = cuts()


def grid(n, d):
    if n >= d:
        return S, S
    r, q = n, 0
    for _ in range(40):
        q *= 2
        if r >= d-r:
            r -= d-r
            q += 1
        else:
            r += r
    return q, q+bool(r)


def admit(lo, hi):
    assert 0 <= lo <= hi
    a = bisect_right(T, grid(lo.numerator, lo.denominator)[0])
    b = bisect_right(T, grid(hi.numerator, hi.denominator)[1])
    return a if a == b else None


def xyz_bounds(box):
    return [(max(F(0), sum(w*box[i][w < 0] for i, w in enumerate(row))/d),
             max(F(0), sum(w*box[i][w >= 0] for i, w in enumerate(row))/d))
            for row, d in M]


def square(lo, hi):
    return (0 if lo <= 0 <= hi else min(lo*lo, hi*hi), max(lo*lo, hi*hi))


def power(box):
    a, b = [square(*q) for q in box]
    return a[0]+b[0], a[1]+b[1]


def main():
    rng = Random(369)
    # Independently generated native table fingerprints; every boundary
    # also checked directly against the forward transfer branch.
    assert len(T) == 255
    assert sum(T) == 86991573088118
    assert sum((j+1)*v for j, v in enumerate(T)) == 16908770539537224
    for j, v in enumerate(T):
        assert reference(F(v-1, S)) == j
        assert reference(F(v, S)) == j+1
        assert admit(F(v-1, S), F(v, S)) is None
    # Rounded standard constants have a tiny knee discontinuity, but
    # neither side crosses an 8-bit nearest-code boundary.
    assert reference(F(31308, 10**7)) == 10
    assert reference(F(31308, 10**7)+F(1, 10**15)) == 10
    ncheck = naccepted = 0
    for _ in range(4000):
        d = rng.randrange(1, 1 << 128)
        n = rng.randrange(0, 2*d)
        a, b = grid(n, d)
        z = min(F(1), F(n, d))*S
        assert a <= z <= b and b-a <= 1
        lo = F(n, d)
        hi = lo+F(rng.randrange(0, 100), 10**5)
        q = admit(lo, hi)
        if q is not None:
            assert q == reference(lo) == reference(hi)
            naccepted += 1
        ncheck += 1
    xyz = 0
    for _ in range(500):
        box = [(F(a, 1000), F(a+rng.randrange(0, 5), 1000))
               for a in [rng.randrange(0, 1500) for _ in range(3)]]
        v = xyz_bounds(box)
        for corner in product(*box):
            for (row, d), (lo, hi) in zip(M, v):
                x = max(F(0), sum(w*t for w, t in zip(row, corner))/d)
                assert lo <= x <= hi
                q = admit(lo, hi)
                if q is not None:
                    assert reference(x) == q
                xyz += 1
    box_checks = detector_checks = 0
    for _ in range(500):
        lows, highs, truths = [], [], []
        for _ in range(5):
            # All coordinates use exact integer amplitude units.
            box = [[0, 0], [0, 0]]
            truth = [0, 0]
            paths = []
            for _ in range(7):
                p = []
                for k in range(2):
                    c, e = rng.randrange(-20, 21), rng.randrange(0, 4)
                    x = rng.randrange(c-e, c+e+1)
                    box[k][0] += c-e
                    box[k][1] += c+e
                    truth[k] += x
                    p.append(x)
                paths.append(p)
            lo, hi = power(box)
            direct = sum(x*x for x in truth)
            pairs = sum(a*c+b*d for a, b in paths for c, d in paths)
            assert lo <= direct == pairs <= hi
            lows.append(lo)
            highs.append(hi)
            truths.append(direct)
            box_checks += 1
        for _ in range(3):
            w = [rng.randrange(0, 7) for _ in lows]
            lo = sum(a*b for a, b in zip(w, lows))
            hi = sum(a*b for a, b in zip(w, highs))
            exact = sum(a*b for a, b in zip(w, truths))
            assert lo <= exact <= hi
            detector_checks += 1
    print('threshold endpoint/crossing checks:', 3*len(T))
    print('rational interval checks:', ncheck, 'admitted:', naccepted)
    print('signed XYZ corner/channel checks:', xyz)
    print('coherent box/pair identity checks:', box_checks)
    print('weighted detector enclosures:', detector_checks)
    print('threshold fingerprints:', sum(T), sum((j+1)*v for j, v in enumerate(T)))
    print('wide clipped interval:', admit(F(1), F(5)))
    print('one Q40 unit crossing:', admit(F(T[100]-1, S), F(T[100], S)))


if __name__ == '__main__':
    main()
