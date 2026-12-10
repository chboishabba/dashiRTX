"""Exact finite endpoint replacement vs full refold; no native timing claim."""
from random import Random
from heapq import heapify, heappop, heappush


def add(a, b):
    return a[0]+b[0], a[1]+b[1]


def replace(total, old, left, right):
    return tuple(total[i]-old[i]+left[i]+right[i] for i in range(2))


def fold(terms):
    return sum(t[0] for t in terms.values()), sum(t[1] for t in terms.values())


def run(splits, seed):
    rng = Random(seed)
    # Each synthetic angular cell encloses a nonnegative exact witness.
    active = {i: (0, 2**30) for i in range(5)}
    exact = {i: rng.randrange(2**30+1) for i in active}
    truth = sum(exact.values())
    heap = [(-(h-l), i) for i, (l,h) in active.items()]
    heapify(heap)
    total = best = fold(active)
    full_evals = incremental_evals = priority_full = priority_incremental = 5
    checks = 0
    for _ in range(splits):
        _, i = heappop(heap)
        old = active.pop(i)
        v = exact.pop(i)
        x = rng.randrange(v+1)
        y = v-x
        # Outward finite child enclosures; child sum need not be nested.
        a = max(0,x-rng.randrange(2**20)), x+rng.randrange(2**20)
        b = max(0,y-rng.randrange(2**20)), y+rng.randrange(2**20)
        j = max(active.keys(), default=-1)+1
        if j == i:
            j += 1
        active[i], active[j] = a,b
        exact[i], exact[j] = x,y
        for k,t in [(i,a),(j,b)]:
            heappush(heap, (-(t[1]-t[0]), k))
        total = replace(total,old,a,b)
        full = fold(active)
        assert total == full
        best = max(best[0],total[0]),min(best[1],total[1])
        assert best[0] <= truth <= best[1]
        assert sum(exact.values()) == truth
        checks += 3
        full_evals += len(active)
        incremental_evals += 2
        priority_full += len(active)-1
        priority_incremental += 2
    return checks,full_evals,incremental_evals,priority_full,priority_incremental


if __name__ == '__main__':
    for k in (16,64,256,1024):
        rows = [run(k,369+s) for s in range(20)]
        print(k, *map(sum,zip(*rows)))
