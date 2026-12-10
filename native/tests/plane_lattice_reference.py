"""Independent regular-lattice acquisition and progressive admission visual."""
from collections import defaultdict, Counter
from bisect import bisect_left, bisect_right
from random import Random
from pathlib import Path
from plane_batch_reference import Batch, camera_stats
from plane_camera_reference import layout, rect
from plane_water_reference import facet, sample
from plane_region_reference import Tree
from plane_clip_reference import integrate


def lattice(source,keys,pitch,scale,depth,reproject=None,ratio=1):
    groups=defaultdict(lambda:defaultdict(dict));work=Counter();out=[[0,0] for _ in keys]
    for i,(x,y) in enumerate(keys):
        row=groups[(x%pitch,y%pitch)][y//pitch];assert x//pitch not in row
        row[x//pitch]=i;work['index']+=1
    p=pitch*scale;fine={}
    for (a,b),rows in groups.items():
        r=(a*scale,b*scale);ys=sorted(rows);xs={y:sorted(row) for y,row in rows.items()}
        def rectangle(x,y):return ((r[0]+p*x,r[0]+p*(x+1)),(r[1]+p*y,r[1]+p*(y+1)))
        stack=[source.root]
        while stack:
            j=stack.pop();work['nodes']+=1;kids,cell,_,(lo,hi,t,_)=source.nodes[j]
            x0,y0=((lo[k]-r[k])//p for k in range(2));x1,y1=((hi[k]-r[k])//p for k in range(2))
            if x0==x1 and y0==y1:
                work['keys']+=1;i=rows.get(y0,{}).get(x0)
                if i is None:continue
                if all(lo[k]>=u and hi[k]<v for k,(u,v) in enumerate(rectangle(x0,y0))):
                    work['accepted']+=1
                    for k in range(2):out[i][k]+=t[k]*4**depth
                    continue
            any_key=False
            for y in ys[bisect_left(ys,y0):bisect_right(ys,y1)]:
                work['rows']+=1;row=xs[y];l=bisect_left(row,x0);h=bisect_right(row,x1)
                if cell is None:
                    work['keys']+=1
                    if l<h:any_key=True;break
                else:
                    for x in row[l:h]:
                        work['keys']+=1;work['leaf']+=1;i=rows[y][x]
                        for j in (2*cell,2*cell+1):
                            if reproject is not None and j not in fine:
                                fine[j]=reproject(j);work['refined_facets']+=1
                            pp,e,t,*_=fine[j] if reproject is not None else source.f[j]
                            rr=tuple((a*ratio,b*ratio) for a,b in rectangle(x,y))
                            u,v,c,d,_=integrate(pp,e,rr,depth);work['integration']+=c+d
                            out[i][0]+=u*t[0];out[i][1]+=v*t[1]
            if cell is None and any_key:stack.extend(kids)
    return [tuple(v) for v in out],work


def run():
    rng=Random(369);checks=0
    for j in range(30):
        n=3;pitch=2000;scale=64;h=[rng.randrange(-100,101) for _ in range(n*n)]
        source=Tree(n,[facet(n,i,pitch,800000,h,projection_scale=scale) for i in range(2*n*n)])
        keys=sorted({(rng.randrange(-15,16)*pitch+rng.choice((0,333)),rng.randrange(-15,16)*pitch+rng.choice((0,777))) for _ in range(70)})
        truth=[tuple(source.pull(tuple((a*scale,b*scale) for a,b in rect(k)),5)[0]) for k in keys]
        v,_=lattice(source,keys,pitch,scale,5);assert v==truth;checks+=len(keys)
    print('sparse translated exact comparisons',checks)
    n=18;scale=64;depth=8;w=26;pupil=[(0,0,2),(8000,0,1),(-8000,0,1),(0,8000,1),(0,-8000,1)]
    for time,focus in [(0.,20000),(0.,40000),(.025,40000)]:
        source=Tree(n,[facet(n,i,2000,800000,sample(n,2000,800000,time),projection_scale=scale) for i in range(2*n*n)])
        _,rows,rev=layout(w,w,focus,pupil,(-8000,-8000));keys=sorted(rev)
        rs=[tuple((a*scale,b*scale) for a,b in rect(k)) for k in keys]
        flat=[source.pull(r,depth) for r in rs];truth=[tuple(v) for v,_ in flat]
        v,work=lattice(source,keys,2000,scale,depth);assert v==truth;checks+=len(keys)
        print('lattice',time,focus,'scalar region/integration',sum(q[0] for _,q in flat),sum(q[2] for _,q in flat),'work',dict(work))
        stats,status=camera_stats(rows,keys,v,depth)
        cache=dict(zip(keys,v));old=status
        for precision in (256,1024):
            selected=sorted({k for row,a in zip(rows,status) if not a[1] for k,_ in row})
            h=sample(n,2000,800000,time)
            reproject=lambda j:facet(n,j,2000,800000,h,projection_scale=precision)
            acquired,work=lattice(source,selected,2000,scale,depth,reproject,precision//scale)
            # Independent global fine source hierarchy comparator. Both
            # enclosures concern the same physical source; coarse support
            # pruning may remove false-positive fine hull contributions.
            fine=Tree(n,[reproject(i) for i in range(2*n*n)])
            for k,(a,b) in zip(selected,acquired):
                c,d=cache[k];e,f=fine.pull(tuple((x*precision,y*precision) for x,y in rect(k)),depth)[0]
                assert max(a,c,e)<=min(b,d,f);checks+=1
                cache[k]=(max(a,c),min(b,d))
            stats,status=camera_stats(rows,keys,[cache[k] for k in keys],depth)
            assert all(not a[1] or z[1] for a,z in zip(old,status));checks+=len(status);old=status
            print('precision',time,focus,precision,'selected',len(selected),'work',dict(work),'admission',dict(stats))
        if focus==20000:
            b=Batch(source,rs,depth);states=[]
            for limit in (128,1024,4096,100000):
                b.advance(limit);stats,status=camera_stats(rows,keys,b.snapshot(),depth);states.append((b.work['pairs'],stats,status))
    print('total lattice exact comparisons',checks)
    return states


def visual(states):
    # Draw each 26x26 map as contiguous horizontal runs in SVG paths.
    s=['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 920 365" font-family="sans-serif" fill="#193343">',
       '<rect width="920" height="365" fill="#f7fafc"/>',
       '<text x="20" y="28" font-size="22">Progressive camera admission — shared source cut</text>',
       '<text x="20" y="49" font-size="12">26 × 26 pixels, finite water model, same physical state. Independent reference, not native output.</text>']
    colours={('dark',True):'#e2e8f0',('positive',True):'#087f8c',('positive',False):'#e9a23b',('uncertain',False):'#9c548a',('uncertain',True):'#8ab5ad',('dark',False):'#e9a23b'}
    for j,(pairs,stats,status) in enumerate(states):
        x=20+j*225;y=86;size=7
        s.append(f'<text x="{x}" y="73" font-size="13">{pairs:,} processed pairs</text>')
        for k,colour in colours.items():
            path=[]
            for yy in range(26):
                xx=0
                while xx<26:
                    if status[(25-yy)*26+xx]!=k:xx+=1;continue
                    start=xx
                    while xx<26 and status[(25-yy)*26+xx]==k:xx+=1
                    width=(xx-start)*size
                    path.append(f'M{x+start*size} {y+yy*size}h{width}v7h-{width}z')
            if path:s.append(f'<path d="{"".join(path)}" fill="{colour}"/>')
        s.append(f'<text x="{x}" y="288" font-size="12">Lit and admitted: {stats["positive_admitted"]}/{stats["positive"]}</text>')
        s.append(f'<text x="{x}" y="306" font-size="12">Dark: {stats["dark"]} · uncertain: {stats["uncertain"]}</text>')
    for j,(label,colour) in enumerate([('Lit and admitted','#087f8c'),('Lit, unresolved','#e9a23b'),('Uncertain support','#9c548a'),('Proven dark','#e2e8f0')]):
        x=20+j*225;s.append(f'<rect x="{x}" y="329" width="12" height="12" fill="{colour}"/><text x="{x+18}" y="339" font-size="12">{label}</text>')
    s.append('</svg>');return '\n'.join(s)+'\n'


if __name__=='__main__':Path(__file__).with_name('plane_batch.svg').write_text(visual(run()))
