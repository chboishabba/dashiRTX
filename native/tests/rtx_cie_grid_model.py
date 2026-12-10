"""Exact finite CIE-shaped observer model and official file verifier.
Synthetic fixtures do not constitute calibrated CIE data or Rust execution.
Official source: CIE 2019, DOI 10.25039/CIE.DS.xvudnb9b, CC BY-SA 4.0.
"""
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from random import Random
import sys

S = 1 << 40
SHA256 = 'fa663e3535a7e0763a745993a1f0a192eb0275ac46ad2d1befd7626841e713c1'


def verify_official(path):
    raw = Path(path).read_bytes()
    if sha256(raw).hexdigest() != SHA256:
        raise ValueError('official CIE SHA-256 mismatch')
    rows = [line.split(',') for line in raw.decode('ascii').splitlines()]
    if len(rows) != 471:
        raise ValueError('CIE grid extent')
    for i,row in enumerate(rows):
        if len(row) != 4 or int(row[0]) != 360+i or min(map(F,row[1:])) < 0:
            raise ValueError('CIE row')
    print('Official CIE 1931 CSV verified:', SHA256)


def regrid(n,d):
    assert n >= 0 and d > 0
    w,r = divmod(n,d)
    q = 0
    for _ in range(40):
        q *= 2
        if r >= d-r:
            r -= d-r
            q += 1
        else:
            r += r
    return w*S+q,w*S+q+bool(r)


def box(x):
    return regrid(x.numerator,x.denominator)


def cell_hull(row,i):
    a = [row[i],row[i-1] if i else (0,0),row[i+1] if i+1<len(row) else (0,0)]
    return min(x[0] for x in a),max(x[1] for x in a)


def main():
    rng = Random(369)
    for _ in range(5000):
        d = rng.randrange(1,1<<128)
        n = rng.randrange(0, min(20*d,1<<128))
        l,h = regrid(n,d)
        assert l <= F(n*S,d) <= h and h-l <= 1
    cells = 0
    detectors = 0
    for _ in range(100):
        # Synthetic 471-wavelength tables with exact decimal entries.
        table = [[F(rng.randrange(0,180000),100000) for i in range(471)] for k in range(3)]
        weights = [[box(x) for x in row] for row in table]
        indices = [rng.randrange(471) for i in range(30)]
        energy = [0]*471
        atoms = [(i,rng.randrange(0,1<<75)) for i in indices]
        for i,e in atoms:
            energy[i] += e
        energies = [regrid(x,1<<80) for x in energy]
        for row,grid in zip(table,weights):
            hull = [cell_hull(grid,i) for i in range(471)]
            actual = []
            for i,e in atoms:
                # Reference piecewise linear interpolation inside a centered cell.
                d = F(rng.randrange(-500,501),1000)
                j = i+(1 if d>=0 else -1)
                x = row[i]*(1-abs(d))+row[j]*abs(d) if 0<=j<471 else (row[i] if d==0 else F(0))
                assert hull[i][0] <= S*x <= hull[i][1]
                actual.append(x*F(e,1<<80))
                cells += 1
            # Use exact sample points for the full finite observer.
            for bounds,truth in [(grid,sum(w*F(e,1<<80) for w,e in zip(row,energy))),
                                 (hull,sum(actual))]:
                low = sum(a[0]*b[0] for a,b in zip(bounds,energies))
                high = sum(a[1]*b[1] for a,b in zip(bounds,energies))
                l = regrid(low,S*S)[0]
                h = regrid(high,S*S)[1]
                assert l <= S*truth <= h
                detectors += 1
    print('unclipped rational regrid checks: 5000')
    print('piecewise-linear cell sample checks:',cells)
    print('finite 471-bin detector enclosures:',detectors)
    try:
        verify_official(__file__)
    except ValueError:
        print('wrong-file checksum refusal: passed')
    else:
        raise AssertionError('checksum refusal')


if __name__ == '__main__':
    if len(sys.argv)>1:
        verify_official(sys.argv[1])
    else:
        main()
