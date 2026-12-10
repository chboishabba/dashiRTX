"""Independent finite pupil/camera, regional demand and spectral factor controls.
No native execution; the display diagnostic is not a certified native image.
"""
from fractions import Fraction as F
from collections import defaultdict
from random import Random
from math import floor, ceil
from plane_water_reference import facet, sample, Q
from plane_region_reference import Tree, summary
from plane_clip_reference import integrate
import sympy as S

PITCH=2000; Z=20000; DEPTH=5; DEN=Q*4**DEPTH
# CIE 018:2019 Table 6, repository-pinned 550 and 610 nm rows.
CIE=[list(map(F,row.split(','))) for row in (
    '0.433449900000,0.9949501000000,0.008749999000',
    '1.002600000000,0.5030000000000,0.000340000000')]
XYZ=[sum(v)/20 for v in zip(*CIE)]
Q40=1<<40

def layout(w,h,focus,samples,base):
    shifts=defaultdict(int)
    for a,b,v in samples:
        shift=tuple(F(x*(focus-Z),focus) for x in (a,b))
        assert all(x.denominator==1 for x in shift)
        shifts[tuple(base[k]+int(shift[k]) for k in range(2))]+=v
    rows=[];rev=defaultdict(list)
    for y in range(h):
        for x in range(w):
            row=[]
            for b,v in sorted(shifts.items()):
                key=(b[0]+PITCH*x,b[1]+PITCH*y)
                rev[key].append(len(rows));row.append((key,v))
            rows.append(row)
    return shifts,rows,rev

def rect(key):return tuple((v,v+PITCH) for v in key)

def dirty(w,h,shifts,pairs):
    out=set();visits=links=0
    for pair in pairs:
        for lo,hi,*_ in pair:
            for b in shifts:
                spans=[];visits+=1
                for k,n in enumerate((w,h)):
                    l=max(0,min(n,(lo[k]-b[k])//PITCH))
                    r=max(0,min(n,(hi[k]-b[k])//PITCH+1))
                    spans.append(range(l,r))
                links+=len(spans[0])*len(spans[1])
                out.update((b[0]+PITCH*x,b[1]+PITCH*y) for x in spans[0] for y in spans[1])
    return out,visits,links

def dirty_union(w,h,shifts,pairs):
    groups=defaultdict(list);ranges=candidates=steps=0
    for pair in pairs:
        for lo,hi,*_ in pair:
            for b in shifts:
                spans=[];ranges+=1
                for k,n in enumerate((w,h)):
                    a=max(0,min(n,(lo[k]-b[k])//PITCH))+b[k]//PITCH
                    z=max(0,min(n,(hi[k]-b[k])//PITCH+1))+b[k]//PITCH
                    spans.append((a,z))
                (x0,x1),(y0,y1)=spans
                count=(x1-x0)*(y1-y0);candidates+=count
                if count:groups[tuple(v%PITCH for v in b)].append((x0,x1,y0,y1))
    out=set();emitted=0
    for residue,rs in groups.items():
        events=defaultdict(list)
        for x0,x1,y0,y1 in rs:
            events[y0].append(((x0,x1),1));events[y1].append(((x0,x1),-1))
        active=defaultdict(int);prev=None
        for y,changes in sorted(events.items()):
            if prev is not None:
                merged=[]
                for a,b in sorted(active):
                    steps+=1
                    if merged and a<=merged[-1][1]:merged[-1][1]=max(b,merged[-1][1])
                    else:merged.append([a,b])
                for a,b in merged:
                    emitted+=(y-prev)*(b-a)
                    out.update((residue[0]+PITCH*i,residue[1]+PITCH*j) for i in range(a,b) for j in range(prev,y))
            for span,delta in changes:
                steps+=1;active[span]+=delta
                assert active[span]>=0
                if not active[span]:del active[span]
            prev=y
    assert emitted==len(out)
    return out,ranges,candidates,steps,emitted

def shade(row,cache):
    # Source triangle area PITCH²/2, equal receiver pixel area PITCH².
    weights=sum(v for _,v in row)
    return tuple(F(sum(cache[k][i]*v for k,v in row),2*DEN*weights) for i in range(2))

def xyz_box(f):
    # Independent rational proof control for outward Q40 factorization.
    q=[(floor(x*Q40),ceil(x*Q40)) for x in XYZ]
    a,b=floor(f[0]*Q40),ceil(f[1]*Q40)
    return [(F(x*a,Q40**2),F(y*b,Q40**2)) for x,y in q]

def check_colour(f):
    for x,(lo,hi) in zip(XYZ,xyz_box(f)):
        assert lo<=x*f[0]<=x*f[1]<=hi

def frame(rows,cache):return [shade(r,cache) for r in rows]

def run():
    rng=Random(369);checks=0
    # Independent straight-line intersection through the focal plane.
    for _ in range(2000):
        Foc=rng.randrange(1,100);z=rng.randrange(1,100)
        a=rng.randrange(-20,21);u=F(rng.randrange(-20,21),7);o=rng.randrange(-10,11)
        focus=o+Foc*u
        truth=o+a+F(z,Foc)*(focus-o-a)
        assert truth==o+z*u+a*(1-F(z,Foc));checks+=1
        assert o+a+F(Foc,Foc)*(focus-o-a)==focus;checks+=1
    # Exact old/new support coverage, including boundary-touching and
    # multiple pupil samples sharing the same demand.
    w=h=12;base=(-3000,-3000);pupil=[(0,0,2),(4000,0,1),(-4000,0,1),(0,4000,1),(0,-4000,1)]
    shifts,rows,rev=layout(w,h,40000,pupil,base)
    for _ in range(1000):
        pair=[]
        for k in range(2):
            a=tuple(rng.randrange(-12000,32001,1000) for _ in range(2));b=tuple(rng.randrange(-12000,32001,1000) for _ in range(2))
            pair.append((tuple(map(min,zip(a,b))),tuple(map(max,zip(a,b)))))
        selected,_,_=dirty(w,h,shifts,[pair])
        expected={key for key in rev if any(all(lo[k]<key[k]+PITCH and hi[k]>=key[k] for k in range(2)) for lo,hi in pair)}
        assert selected==expected;checks+=1
        # Nonzero lattice residue adds a genuinely different translated grid.
        extra=dict(shifts);extra[(base[0]+333,base[1]+777)]=1
        for ss in (shifts,extra):
            a,_,_=dirty(w,h,ss,[pair]);b,*_=dirty_union(w,h,ss,[pair]);assert a==b;checks+=1
    # Focus-only reuse and exact retained optical revisions, using the
    # same finite facet law but independent full-pull reconstruction.
    n=9;dx=PITCH;D=800000;heights=sample(n,dx,D,0.)
    fs=[facet(n,j,dx,D,heights) for j in range(2*n*n)];tree=Tree(n,fs[:])
    w=h=8;base=(-1000,-1000);shifts,rows,rev=layout(w,h,20000,pupil,base)
    query=lambda t,k:tuple(t.pull(rect(k),DEPTH)[0])
    cache={k:query(tree,k) for k in rev}
    first=len(cache);before=frame(rows,cache)
    shifts,rows,rev=layout(w,h,40000,pupil,base)
    reused=len(set(cache)&set(rev));cache={k:cache[k] if k in cache else query(tree,k) for k in rev}
    assert cache=={k:query(tree,k) for k in rev};checks+=1
    previous=frame(rows,cache)
    assert before!=previous;checks+=1
    print('focus unique',first,len(cache),'reused',reused,'new',len(cache)-reused,'pupil links',sum(map(len,rows)))
    counts=defaultdict(int)
    for step in range(8):
        old=fs;newh=heights[:]
        if step==6:newh=sample(n,dx,D,.008)
        elif step!=7:
            j=rng.randrange(n*n);newh[j]=max(-500,min(500,newh[j]+rng.randrange(-60,61)))
        new=[facet(n,j,dx,D,newh) for j in range(2*n*n)]
        ids=[j for j in range(len(new)) if old[j][:3]!=new[j][:3]]
        pairs=[(summary(old[j]),summary(new[j])) for j in ids]
        tree.edit(ids,new);keys,rs,ls=dirty(w,h,shifts,pairs)
        merged,_,_,sweep,emitted=dirty_union(w,h,shifts,pairs);assert merged==keys;checks+=1
        nextcache=cache.copy();pixels=set()
        for k in keys:
            value=query(tree,k)
            if value!=cache[k]:
                nextcache[k]=value;pixels.update(rev[k])
        cold=Tree(n,new[:]);truth={k:query(cold,k) for k in rev}
        assert nextcache==truth;checks+=1
        replay=previous[:]
        for i in pixels:replay[i]=shade(rows[i],nextcache)
        actual=frame(rows,truth);assert replay==actual;checks+=1
        for f in actual:check_colour(f);checks+=3
        category='local' if step<6 else ('global' if step==6 else 'static')
        for name,v in [('demand_queries',len(keys)),('cold_queries',len(rev)),('changed_facets',len(ids)),('support_ranges',rs),('support_links',ls),('sweep_visits',sweep),('unique_links',emitted),('colour_pixels',len(pixels)),('changed_flux_pixels',sum(a!=b for a,b in zip(previous,actual)))]:counts[category+'_'+name]+=v
        if step==7:assert not keys and not pixels;checks+=1
        cache,previous,fs,heights=nextcache,actual,new,newh
    # Visible synthetic local edits on an initially flat illuminated patch.
    # This is not a sparse physical-fluid evolution benchmark.
    heights=[0]*(n*n);fs=[facet(n,j,dx,D,heights) for j in range(2*n*n)]
    tree=Tree(n,fs[:]);cache={k:query(tree,k) for k in rev};vis=defaultdict(int)
    for j in (4*n+4,3*n+3,4*n+5,4*n+4,3*n+3,4*n+5):
        heights[j]=5 if heights[j]==0 else 0
        new=[facet(n,i,dx,D,heights) for i in range(2*n*n)]
        ids=[i for i in range(len(new)) if fs[i][:3]!=new[i][:3]]
        pairs=[(summary(fs[i]),summary(new[i])) for i in ids]
        keys,rs,ls=dirty(w,h,shifts,pairs);tree.edit(ids,new)
        merged,_,_,sweep,emitted=dirty_union(w,h,shifts,pairs);assert merged==keys;checks+=1
        before=frame(rows,cache);pixels=set()
        for k in keys:
            v=query(tree,k)
            if v!=cache[k]:cache[k]=v;pixels.update(rev[k])
        cold=Tree(n,new[:]);truth={k:query(cold,k) for k in rev}
        assert cache==truth;checks+=1
        replay=before[:]
        for i in pixels:replay[i]=shade(rows[i],cache)
        assert replay==frame(rows,truth);checks+=1
        for name,v in [('queries',len(keys)),('cold_queries',len(rev)),('ranges',rs),('links',ls),('sweep_visits',sweep),('unique_links',emitted),('colour_pixels',len(pixels)),('changed_flux_pixels',sum(a!=b for a,b in zip(before,replay)))]:vis[name]+=v
        fs=new
    print('visible local edits',dict(vis))
    # Positive spectral combination commutes with pupil averaging.
    a,b,u,v,c=S.symbols('a b u v c')
    assert S.expand(c*(u*a+v*b)-(u*c*a+v*c*b))==0;checks+=1
    print('assertions',checks,dict(counts))

if __name__=='__main__':run()
