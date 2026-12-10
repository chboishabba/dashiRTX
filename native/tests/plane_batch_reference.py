"""Independent exact shared source/demand cut and progressive camera control."""
from heapq import heappush, heappop
from random import Random
from collections import Counter
from fractions import Fraction as F
from plane_water_reference import facet, sample, Q
from plane_region_reference import Tree
from plane_clip_reference import integrate
from plane_camera_reference import layout, rect, PITCH
from plane_camera_visual import codes


def hull(rects):
    return tuple((min(r[k][0] for r in rects),max(r[k][1] for r in rects)) for k in range(2))
def common(rects):
    return tuple((max(r[k][0] for r in rects),min(r[k][1] for r in rects)) for k in range(2))
def extent(r):return max(b-a for a,b in r)


class Batch:
    def __init__(self,source,rects,depth):
        self.s=source;self.d=depth;self.n=len(rects);self.nodes=[];self.work=Counter();self.queue=[]
        def build(items):
            self.work['build_visits']+=len(items)
            rs=[r for _,r in items];h=hull(rs);c=common(rs)
            if len(items)==1:kids=[];i=items[0][0]
            else:
                axis=int(h[1][1]-h[1][0]>h[0][1]-h[0][0]);items.sort(key=lambda v:(sum(v[1][axis]),v[0]))
                m=len(items)//2;kids=[build(items[:m]),build(items[m:])];i=None
            j=len(self.nodes);self.nodes.append((h,c,kids,i,len(items)));return j
        self.root=build(list(enumerate(rects)));self.sums=[[0,0] for _ in self.nodes];self.enqueue(source.root,self.root)
    def upper(self,s):return self.s.nodes[s][3][2][1]*4**self.d
    def enqueue(self,s,q):
        u=self.upper(s)
        if u:
            self.sums[q][1]+=u;heappush(self.queue,(-u*self.nodes[q][4],-s,-q));self.work['peak']=max(self.work['peak'],len(self.queue))
    def advance(self,limit):
        for _ in range(limit):
            if not self.queue:break
            _,s,q=heappop(self.queue);s=-s;q=-q
            kids,cell,_,(lo,hi,t,_)=self.s.nodes[s];h,c,ds,i,_=self.nodes[q];u=self.upper(s)
            self.work['pairs']+=1;self.sums[q][1]-=u
            if any(hi[k]<h[k][0] or lo[k]>=h[k][1] for k in range(2)):self.work['reject']+=1
            elif all(lo[k]>=c[k][0] and hi[k]<c[k][1] for k in range(2)):
                self.work['accept']+=1;self.sums[q][0]+=t[0]*4**self.d;self.sums[q][1]+=u
            elif cell is not None and i is not None:
                self.work['leaf']+=1
                for j in (2*cell,2*cell+1):
                    p,e,t,*_=self.s.f[j];a,b,w,v,f=integrate(p,e,h,self.d);self.work['integration']+=w+v
                    self.sums[q][0]+=a*t[0];self.sums[q][1]+=b*t[1]
            elif ds and (cell is not None or extent(h)>=extent(tuple(zip(lo,hi)))):
                self.work['demand_split']+=1
                for j in ds:self.enqueue(s,j)
            else:
                self.work['source_split']+=1
                for j in kids:self.enqueue(j,q)
    def snapshot(self):
        out=[None]*self.n;stack=[(self.root,(0,0))]
        while stack:
            q,v=stack.pop();self.work['snapshot']+=1
            v=tuple(a+b for a,b in zip(v,self.sums[q]));_,_,kids,i,_=self.nodes[q]
            if i is not None:out[i]=v
            else:stack.extend((j,v) for j in kids)
        return out


def compare(source,rects,depth,checkpoints):
    flat=[source.pull(r,depth) for r in rects];truth=[tuple(v) for v,_ in flat];b=Batch(source,rects,depth)
    old=b.snapshot();checks=0;snaps=[]
    for limit in checkpoints:
        b.advance(limit);new=b.snapshot()
        for (a,z),(c,d),(e,f) in zip(old,new,truth):
            assert a<=c<=e<=f<=d<=z;checks+=1
        old=new;snaps.append((b.work['pairs'],len(b.queue),new))
    while b.queue:b.advance(100000)
    new=b.snapshot();assert new==truth;checks+=len(rects)
    snaps.append((b.work['pairs'],0,new))
    return b,flat,checks,snaps


def camera_stats(rows,keys,values,depth):
    lookup=dict(zip(keys,values));out=Counter();status=[]
    for row in rows:
        den=2*Q*4**depth*sum(v for _,v in row)
        f=tuple(F(sum(lookup[k][i]*v for k,v in row),den) for i in range(2))
        _,admitted=codes(f);kind='positive' if f[0]>0 else 'uncertain' if f[1]>0 else 'dark'
        out[kind]+=1;out[kind+'_admitted']+=admitted;status.append((kind,admitted))
    return out,status


def run():
    rng=Random(369);checks=0
    for j in range(30):
        n=3;h=[rng.randrange(-80,81) for _ in range(n*n)];scale=64
        fs=[facet(n,i,2000,800000,h,projection_scale=scale) for i in range(2*n*n)]
        # Arbitrary overlapping/duplicate detector demands and one complete cover.
        rs=[tuple((a*scale,(a+w)*scale) for a,w in [(rng.randrange(-20000,20000),rng.randrange(100,16000)),(rng.randrange(-20000,20000),rng.randrange(100,16000))]) for _ in range(20)]
        rs.extend([rs[0],((-100000*scale,100000*scale),(-100000*scale,100000*scale))])
        _,_,c,_=compare(Tree(n,fs),rs,5,[1,17,101]);checks+=c
    print('random exact interval comparisons',checks)
    n=18;scale=64;depth=8;w=26
    pupil=[(0,0,2),(8000,0,1),(-8000,0,1),(0,8000,1),(0,-8000,1)]
    results=[]
    for time,focus in [(0.,20000),(0.,40000),(.025,40000)]:
        source=Tree(n,[facet(n,i,2000,800000,sample(n,2000,800000,time),projection_scale=scale) for i in range(2*n*n)])
        _,rows,rev=layout(w,w,focus,pupil,(-8000,-8000));keys=sorted(rev)
        rs=[tuple((a*scale,b*scale) for a,b in rect(k)) for k in keys]
        b,flat,c,snaps=compare(source,rs,depth,[128,1024,4096,8192,16384]);checks+=c
        print('frame',time,focus,'demands',len(keys),'single region',sum(v[0] for _,v in flat),'single integration',sum(v[2] for _,v in flat),'batch',dict(b.work))
        prev=None;states=[]
        for pairs,pending,values in snaps:
            stats,status=camera_stats(rows,keys,values,depth)
            if prev is not None:assert all(not a[1] or z[1] for a,z in zip(prev,status));checks+=len(status)
            prev=status;states.append((pairs,pending,dict(stats),status))
            print('progress',pairs,pending,dict(stats))
        results.append((time,focus,states))
    print('total counted checks',checks)
    return results


if __name__=='__main__':run()
