"""Independent exact-integer model, not native RTX or optical calibration."""
from itertools import product
from random import Random


def run():
    rng = Random(369)
    cut_checks = edit_checks = refusal_checks = material_checks = 0
    for depth in range(1, 5):
        span = 3 ** depth
        for _ in range(12):
            todo = [(0, 0, span)]
            cut = []
            splits = 0
            while todo:
                x, y, side = todo.pop()
                if side > 1 and rng.randrange(3):
                    s = side // 3
                    todo.extend((x + i * s, y + j * s, s) for i, j in product(range(3), repeat=2))
                    splits += 1
                else:
                    cut.append((x, y, side))
            assert len(cut) == 1 + 8 * splits
            covered = {(i, j) for x, y, s in cut for i in range(x, x+s) for j in range(y, y+s)}
            assert len(covered) == sum(s*s for _, _, s in cut) == span*span
            cut_checks += 1
            rows = {k: (v, v + rng.randrange(100)) for k in cut for v in [rng.randrange(-100, 100)]}
            total = tuple(sum(v[i] for v in rows.values()) for i in range(2))
            for _ in range(20):
                x, y = rng.randrange(span), rng.randrange(span)
                hits = [(x//s*s, y//s*s, s) for s in (3**h for h in range(depth+1)) if (x//s*s, y//s*s, s) in rows]
                assert len(hits) == 1
                k = hits[0]
                old = rows[k]
                v = rng.randrange(-100, 100)
                new = (v, v + rng.randrange(100))
                # A refused staged replacement leaves the published state untouched.
                staged = tuple(total[i]-old[i]+new[i] for i in range(2))
                assert total == tuple(sum(v[i] for v in rows.values()) for i in range(2))
                refusal_checks += 1
                rows[k] = new
                total = staged
                assert total == tuple(sum(v[i] for v in rows.values()) for i in range(2))
                edit_checks += 1
    # Exhaust every two-bin passive matrix with integer denominator 3,
    # every passive nominal matrix, and four nonnegative detector choices.
    den = 3
    cols = [(a,b) for a,b in product(range(den+1), repeat=2) if a+b <= den]
    for nom in product(cols, repeat=2):
        for ref in product(cols, repeat=2):
            e = [sum(abs(a-b) for a,b in zip(n,r)) for n,r in zip(nom,ref)]
            for w in ((0,0),(1,0),(0,1),(1,2)):
                for j in range(2):
                    pred = sum(a*b for a,b in zip(w,nom[j]))
                    actual = sum(a*b for a,b in zip(w,ref[j]))
                    rad = max(w)*e[j]
                    assert max(0,pred-rad) <= actual <= min(max(w)*den,pred+rad)
                    material_checks += 1
    return dict(cut_checks=cut_checks, edit_checks=edit_checks,
                staged_refusal_checks=refusal_checks, material_detector_checks=material_checks)


if __name__ == '__main__':
    print(run())
