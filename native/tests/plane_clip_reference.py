"""Independent exact source clipping and checked-i128 control, not native execution."""
from fractions import Fraction as F
from math import gcd
from random import Random
from plane_water_reference import exact, bound, facet, sample, incidences, Q
from bisect import bisect_right

LIM=2**127

def ck(x):
    if not -LIM<=x<LIM:raise OverflowError
    return x

def area(p,rect,work):
    poly=[(0,0,1),(1,0,1),(0,1,1)]
    def cut(poly,line):
        if not poly:return []
        def side(p):return ck(ck(ck(line[0]*p[0])+ck(line[1]*p[1]))+ck(line[2]*p[2]))
        out=[];a=poly[-1];sa=side(a)
        for b in poly:
            work[0]+=1;sb=side(b)
            if sa<0<sb or sb<0<sa:
                u,v=ck(abs(sa)),ck(abs(sb));d=gcd(u,v);u//=d;v//=d
                q=tuple(ck(ck(x*v)+ck(y*u)) for x,y in zip(a,b));d=gcd(*q)
                out.append(tuple(x//d for x in q))
            if sb>=0:out.append(b)
            a,sa=b,sb
        if len(out)>7:raise OverflowError
        return out
    for k,(l,h) in enumerate(rect):
        if l>=h:return F(0)
        a=p[0][k];x=p[1][k]-a;y=p[2][k]-a;work[0]+=1
        if x==y==0:
            if not l<=a<h:return F(0)
            continue
        poly=cut(poly,(x,y,a-l));poly=cut(poly,(-x,-y,h-a))
        if not poly:return F(0)
    if len(poly)<3:return F(0)
    s=F(0)
    for a,b in zip(poly,poly[1:]+poly[:1]):
        work[0]+=1
        r=F(ck(ck(a[0]*b[1])-ck(a[1]*b[0])),ck(a[2]*b[2]));g=gcd(s.denominator,r.denominator)
        u=r.denominator//g;v=s.denominator//g
        s=F(ck(ck(s.numerator*u)+ck(r.numerator*v)),ck(s.denominator*u))
    assert 0<=abs(s)<=1
    return abs(s)

def integrate(p,e,rect,d):
    scale=4**d;inside=True
    for k,(a,b) in enumerate(rect):
        l=min(v[k] for v in p);h=max(v[k] for v in p);low=l-e;high=h+e
        if high<a or (high==a and l<h) or low>=b:return (0,0,1,0,0)
        inside &= low>=a and (high<b or (high==b and l<h))
    if inside:return (scale,scale,1,0,0)
    work=[0]
    def round_area(a):
        g=gcd(a.denominator,scale);n=ck(a.numerator*(scale//g));den=a.denominator//g
        return n//den,-(-n//den)
    try:
        lo=round_area(area(p,[(a+e,b-e) for a,b in rect],work))
        hi=lo if e==0 else round_area(area(p,[(a-e,b+e) for a,b in rect],work))
        return lo[0],hi[1],1+work[0],0,0
    except OverflowError:
        lo,hi,n=bound(p,e,rect,d)
        return lo,hi,1+work[0],n,1

def row(f,edges,d):
    p,e,t,*_=f;n=len(edges)-1;spans=[]
    for k in range(2):
        spans.append(range(max(0,bisect_right(edges,min(v[k] for v in p)-e)-1),min(n,bisect_right(edges,max(v[k] for v in p)+e))))
    for y in spans[1]:
        for x in spans[0]:
            rect=[(edges[x],edges[x+1]),(edges[y],edges[y+1])]
            lo,hi,w,v,fail=integrate(p,e,rect,d)
            a,b,c=bound(p,e,rect,d)
            assert a<=lo<=hi<=b
            yield y*n+x,(lo*t[0],hi*t[1]),w,v,fail,c,b*t[1]-a*t[0]

def run():
    rng=Random(369);fallbacks=0;checks=0
    for j in range(1500):
        radius=30 if j<1000 else 10**12
        p=[tuple(rng.randrange(-radius,radius+1) for _ in range(2)) for _ in range(3)]
        if j%13==0:p[1]=p[0];p[2]=p[0]
        if j%17==0:p=[(v[0],0) for v in p]
        e=rng.randrange(4);rect=[sorted(rng.sample(range(-radius,radius+1),2)) for _ in range(2)]
        q=[tuple(x+rng.randrange(-e,e+1) for x in v) for v in p]
        lo,hi,_,_,f=integrate(p,e,rect,5);fallbacks+=f
        assert F(lo,1024)<=exact(q,rect)<=F(hi,1024);checks+=1
        a,b,_=bound(p,e,rect,5);assert a<=lo<=hi<=b;checks+=1
        if not f:
            inner=[(a+e,b-e) for a,b in rect];outer=[(a-e,b+e) for a,b in rect]
            A=exact(p,inner) if all(a<b for a,b in inner) else F(0);B=exact(p,outer)
            assert lo==int(A*1024) and hi==-(-(B*1024).numerator//(B*1024).denominator);checks+=1
    print('random checks',checks,'fallbacks',fallbacks)
    n=9;dx=2000;D=800000;edges=list(range(-24000,42001,3000));m=(len(edges)-1)**2
    for d in (3,5):
        counts=[0]*6;previous=None;cache=[];out=None;old=None;oldf=None
        for time in (0.,.002,.004,.006,.008,.008):
            h=sample(n,dx,D,time);fs=[facet(n,j,dx,D,h) for j in range(2*n*n)]
            rows=[];truth=[[0,0] for _ in range(m)];stats=[0]*6
            for f in fs:
                rr=[]
                for i,v,w,fb,fail,c,oldwidth in row(f,edges,d):
                    stats[0]+=w;stats[1]+=fb;stats[2]+=fail;stats[3]+=c;stats[4]+=v[1]-v[0];stats[5]+=oldwidth
                    if v[1]:rr.append((i,v))
                    for k in range(2):truth[i][k]+=v[k]
                rows.append(rr)
            if previous is None:out=[v[:] for v in truth];cache=rows
            elif time==previous:assert out==truth
            else:
                dirty={2*(yy*n+xx)+s for j in range(len(h)) if h[j]!=old[j] for yy in [j//n,(j//n+n-1)%n] for xx in [j%n,(j%n+n-1)%n] for s in (0,1)}
                for j in dirty:
                    if oldf[j][:3]==fs[j][:3]:continue
                    for i,v in cache[j]:
                        for k in range(2):out[i][k]-=v[k]
                    for i,v in rows[j]:
                        for k in range(2):out[i][k]+=v[k]
                    cache[j]=rows[j]
                assert out==truth;counts=[a+b for a,b in zip(counts,stats)]
            previous=time;old=h;oldf=fs
        print('moving depth',d,'guard_clip_steps,fallback_nodes,fallbacks,dyadic_nodes,new_width,old_width',counts)

if __name__=='__main__':run()
