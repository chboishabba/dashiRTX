from fractions import Fraction as F
from random import Random

# Finite positive interaction graph with 3-6 surfaces and four cells each.
# A root or child receiver row uses min/max mass over its receiver cells.
# This is an exact rational model, not a test of Rust or continuum geometry.
def solve(a, e):
    n=len(e)
    m=[[F(i==j)-a[i][j] for j in range(n)]+[e[i]] for i in range(n)]
    for i in range(n):
        d=m[i][i]; m[i]=[v/d for v in m[i]]
        for j in range(n):
            if j!=i:
                d=m[j][i]; m[j]=[x-d*y for x,y in zip(m[j],m[i])]
    return [row[-1] for row in m]

def run():
    rng=Random(369); checks=opens=replays=edits=refreshes=blocked=dirty_reopens=material_reuses=geometry_edits=0
    for trial in range(100):
        ns=rng.randrange(3,7); n=4*ns
        a=[[F(rng.randrange(8), 64*n) if i//4!=j//4 else F(0) for j in range(n)] for i in range(n)]
        e=[F(rng.randrange(1,12),8) for _ in range(ns)]
        roots=[tuple(range(4*s,4*s+4)) for s in range(ns)]
        nodes={r:None for r in roots}; fields={}; cuts={}; generation=0; dirty={}
        def reset():
            q=max(sum(max(sum(a[i][j] for j in s) for i in r) for s in roots if s!=r) for r in roots)
            assert q<1
            cap=max(e)/(1-q)
            for r in nodes: fields[r]=(e[r[0]//4],cap)
            return solve(a,[e[i//4] for i in range(n)])
        truth=reset()
        def mass(r,s):
            v=[sum(a[i][j] for j in s) for i in r]; return min(v),max(v)
        def term(r,s):
            l,h=mass(r,s); x,y=fields[s]; return l*x,h*y
        def total(ts):return tuple(sum(t[k] for t in ts.values()) for k in range(2))
        def replace(t,o,p):return tuple(t[k]-o[k]+p[k] for k in range(2))
        def meet(a,b):
            z=max(a[0],b[0]),min(a[1],b[1]);assert z[0]<=z[1];return z
        def refresh_ancestors():
            for r in sorted(nodes,key=len):
                if nodes[r]:
                    a,b=map(fields.get,nodes[r]);fields[r]=(min(a[0],b[0]),max(a[1],b[1]))
        for step in range(50):
            leaves=[r for r in nodes if nodes[r] is None]
            if step in (16,33):
                e[rng.randrange(ns)]=F(rng.randrange(12),8);generation+=1;truth=reset();edits+=1;material_reuses+=sum(len(c[0]) for c in cuts.values())
            elif step in (22,41):
                # Finite visibility revision: change a subset of the complete interaction.
                i,j=rng.sample(range(ns),2);r,s=roots[i],roots[j]
                changed=set()
                for x in r:
                    for y in s:
                        if rng.randrange(2):
                            new=F(rng.randrange(8),64*n)
                            if a[x][y]!=new:changed.add((x,y));a[x][y]=new
                for r0,(ts,_,_,_) in cuts.items():
                    for s0 in ts:
                        if any((x,y) in changed for x in r0 for y in s0):dirty.setdefault(r0,set()).add(s0)
                generation+=1;truth=reset();geometry_edits+=1
            elif step%3==0 and any(len(r)>1 for r in leaves):
                r=rng.choice([r for r in leaves if len(r)>1]);mid=len(r)//2
                children=r[:mid],r[mid:];nodes[r]=children
                for c in children:nodes[c]=None;fields[c]=fields[r]
                cuts.pop(r,None);dirty.pop(r,None)
            else:
                r=rng.choice(leaves);cold=r not in cuts
                if cold:
                    ts={s:term(r,s) for s in roots if s[0]//4!=r[0]//4};t=best=total(ts)
                else:ts,t,best,g=cuts[r]
                stale=dirty.get(r,set());budget=rng.randrange(5)
                if len(stale)>budget:
                    blocked+=1
                    for k,(lo,hi) in fields.items():
                        for i in k:assert lo<=truth[i]<=hi;checks+=1
                    continue
                dirty_reopens+=len(stale);dirty.pop(r,None)
                if cold:g=generation
                for s in ts:
                    p=term(r,s)
                    if p!=ts[s]:t=replace(t,ts[s],p);ts[s]=p;refreshes+=1
                best=meet(best,t) if g==generation else t
                budget=rng.randrange(3);opened=0
                for _ in range(budget):
                    eligible=[s for s in ts if nodes[s]]
                    if not eligible:break
                    s=max(eligible,key=lambda s:ts[s][1]-ts[s][0]);l,h=nodes[s]
                    p,q=term(r,l),term(r,h);t=replace(t,ts.pop(s),tuple(x+y for x,y in zip(p,q)))
                    ts[l]=p;ts[h]=q;best=meet(best,t);opened+=1;opens+=1
                assert t==total(ts)
                covered=[i for s in ts for i in s]
                assert sorted(covered)==[i for i in range(n) if i//4!=r[0]//4]
                fields[r]=meet(fields[r],tuple(e[r[0]//4]+v for v in best));cuts[r]=ts,t,best,generation
                refresh_ancestors()
                if not cold and not opened:replays+=1
            for r,(lo,hi) in fields.items():
                for i in r:assert lo<=truth[i]<=hi;checks+=1
    print(dict(fixtures=100,steps=5000,point_inclusions=checks,opens=opens,retained_no_open=replays,material_edits=edits,term_refreshes=refreshes,geometry_edits=geometry_edits,dirty_reopens=dirty_reopens,insufficient_dirty_budget=blocked,retained_material_terms=material_reuses))
if __name__=='__main__':run()
