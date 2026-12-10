"""Independent exact source polygon oracle and 2D water detector control.
No native or continuum-wave acceptance claim."""
from fractions import Fraction as F
from math import isqrt, hypot, tanh, sqrt, cos, tau
from bisect import bisect_right
from random import Random
import sympy as S
import mpmath as mp
Q=1<<20
mp.mp.dps=55

def facet(n,j,dx,D,heights,a=3,b=4,projection_scale=1):
    x=j//2%n;y=j//2//n
    v=[(x,y),(x+1,y),(x,y+1)] if j%2==0 else [(x+1,y+1),(x,y+1),(x+1,y)]
    h=[heights[(yy%n)*n+xx%n] for xx,yy in v];sgn=1-2*(j%2)
    g=[sgn*(h[1]-h[0]),sgn*(h[2]-h[0])];gg=sum(x*x for x in g)
    rad=(b*b*dx*dx+(b*b-a*a)*gg)*Q*Q;l=isqrt(rad);u=l+(l*l!=rad)
    p=[];e=0
    for xy,z in zip(v,h):
        point=[]
        for x,k in zip(xy,g):
            nd=[((D+z)*k*(r-a*dx*Q)*projection_scale,dx*r+a*gg*Q) for r in (l,u)]
            lo=min(x//y for x,y in nd);hi=max(-(-x//y) for x,y in nd)
            point.append(x*dx*projection_scale+lo);e=max(e,hi-lo)
        p.append(tuple(point))
    def refl(n0,n1,d0,d1):
        lo=0 if n0<=0<=n1 else min(abs(n0),abs(n1));hi=max(abs(n0),abs(n1))
        L=lo*Q//d1;H=min(Q,-(-hi*Q//d0))
        return L*L//Q,-(-H*H//Q)
    s=refl(a*dx*Q-u,a*dx*Q-l,a*dx*Q+l,a*dx*Q+u)
    r=refl(b*b*dx*Q-a*u,b*b*dx*Q-a*l,b*b*dx*Q+a*l,b*b*dx*Q+a*u)
    return tuple(p),e,(Q-(s[1]+r[1]+1)//2,Q-(s[0]+r[0])//2),v,h,g

def bound(p,e,rect,depth):
    scale=1<<depth;p=tuple(tuple(v*scale for v in x) for x in p)
    rect=[(a*scale,b*scale) for a,b in rect];e*=scale
    stack=[(p,depth)];lo=hi=visits=0
    while stack:
        p,k=stack.pop();visits+=1;inside=True;outside=False
        for axis,(a,b) in enumerate(rect):
            l=min(x[axis] for x in p);h=max(x[axis] for x in p);L=l-e;H=h+e
            if H<a or (H==a and l<h) or L>=b:outside=True;break
            inside &= L>=a and (H<b or (H==b and l<h))
        if outside:continue
        w=1<<(2*k)
        if inside:lo+=w;hi+=w;continue
        if k==0:hi+=1;continue
        a,b,c=p;mid=lambda a,b:tuple((x+y)//2 for x,y in zip(a,b))
        ab,bc,ca=mid(a,b),mid(b,c),mid(c,a)
        stack.extend((x,k-1) for x in [(a,ab,ca),(ab,b,bc),(ca,bc,c),(ab,bc,ca)])
    return lo,hi,visits

def exact(p,rect):
    # Clip the original parameter triangle by affine detector inequalities.
    # This works even if the projected triangle has zero area.
    poly=[(F(0),F(0)),(F(1),F(0)),(F(0),F(1))]
    for k,(l,h) in enumerate(rect):
        vals=[v[k] for v in p]
        if min(vals)==max(vals):
            if not l<=vals[0]<h:return F(0)
            continue
        for edge,sign in [(l,1),(h,-1)]:
            def side(x):return sign*(vals[0]+x[0]*(vals[1]-vals[0])+x[1]*(vals[2]-vals[0])-edge)
            out=[]
            if not poly:return F(0)
            for a,b in zip(poly,poly[1:]+poly[:1]):
                sa,sb=side(a),side(b)
                if sa>=0:out.append(a)
                if (sa<0<sb) or (sb<0<sa):
                    t=sa/(sa-sb);out.append(tuple(x+t*(y-x) for x,y in zip(a,b)))
            poly=out
    if not poly:return F(0)
    return abs(sum(a[0]*b[1]-a[1]*b[0] for a,b in zip(poly,poly[1:]+poly[:1])))

def incidences(f,edges,depth):
    p,e,t,*_=f;n=len(edges)-1
    spans=[]
    for k in range(2):
        spans.append(range(max(0,bisect_right(edges,min(v[k] for v in p)-e)-1),min(n,bisect_right(edges,max(v[k] for v in p)+e))))
    for y in spans[1]:
        for x in spans[0]:
            lo,hi,w=bound(p,e,[(edges[x],edges[x+1]),(edges[y],edges[y+1])],depth)
            yield y*n+x,(lo*t[0],hi*t[1]),w

def sample(n,dx,D,t):
    k=tau/(n*dx*1e-6);omega=sqrt((9.81*k+0.000072*k**3)*tanh(k*D*1e-6))
    return [round(220*cos(tau*x/n-omega*t)+180*cos(tau*y/n-omega*t+0.4)) for y in range(n) for x in range(n)]

def run():
    rng=Random(369);counts=dict(polygon=0,optics=0,frames=0,symbolic=0);warm=cold=reads=0
    for _ in range(500):
        p=[tuple(rng.randrange(-20,21) for _ in range(2)) for _ in range(3)];e=rng.randrange(4)
        q=[tuple(x+rng.randrange(-e,e+1) for x in v) for v in p]
        rect=[sorted(rng.sample(range(-25,26),2)) for _ in range(2)]
        lo,hi,_=bound(p,e,rect,4);actual=exact(q,rect)
        assert F(lo,256)<=actual<=F(hi,256);counts['polygon']+=1
    for _ in range(300):
        n=3;dx=2000;D=800000;h=[rng.randrange(-500,501) for _ in range(n*n)]
        p,e,tr,v,z,g=facet(n,rng.randrange(2*n*n),dx,D,h)
        a=mp.mpf(3)/4;grad=[mp.mpf(x)/dx for x in g];norm=mp.sqrt(1+sum(x*x for x in grad));ci=1/norm
        ct=mp.sqrt(1-a*a*(1-ci*ci));nn=[-x/norm for x in grad]
        d=[(a*ci-ct)*x for x in nn];down=a-(a*ci-ct)*ci
        for j in range(3):
            for k in range(2):
                x=v[j][k]*dx+(D+z[j])*d[k]/down
                assert p[j][k]-mp.mpf('1e-40')<=x<=p[j][k]+e+mp.mpf('1e-40');counts['optics']+=1
        T=1-(((a*ci-ct)/(a*ci+ct))**2+((ci-a*ct)/(ci+a*ct))**2)/2
        assert mp.mpf(tr[0])/Q<=T+mp.mpf('1e-40')<=mp.mpf(tr[1])/Q+mp.mpf('1e-39');counts['optics']+=1
    n=9;dx=2000;D=800000;edges=list(range(-24000,42001,3000));depth=3
    fs=[];out=None;cache=[]
    for time in (0.,0.002,0.004,0.006,0.008,0.008):
        h=sample(n,dx,D,time);new=[facet(n,j,dx,D,h) for j in range(2*n*n)]
        truth=[[0,0] for _ in range((len(edges)-1)**2)]
        rows=[]
        for f in new:
            row=[]
            for i,v,w in incidences(f,edges,depth):
                if out is not None:cold+=w
                if v[1]:row.append((i,v))
                for k in range(2):truth[i][k]+=v[k]
            rows.append(row)
        if out is None:out=[v[:] for v in truth];cache=rows
        else:
            dirty={2*(yy*n+xx)+s for j in range(len(h)) if h[j]!=old[j] for yy in [j//n,(j//n+n-1)%n] for xx in [j%n,(j%n+n-1)%n] for s in (0,1)}
            assert all(fs[j]==new[j] for j in range(len(fs)) if j not in dirty)
            for j in dirty:
                if fs[j][:3]==new[j][:3]:continue
                for i,v in cache[j]:
                    reads+=1
                    for k in range(2):out[i][k]-=v[k]
                row=[]
                for i,v,w in incidences(new[j],edges,depth):
                    warm+=w
                    if v[1]:row.append((i,v))
                    for k in range(2):out[i][k]+=v[k]
                cache[j]=row
            assert out==truth;counts['frames']+=1
        old,fs=h,new
    x,y,c=S.symbols('x y c');M=S.eye(2)+c*S.Matrix([x,y])*S.Matrix([[x,y]])
    assert S.expand(M.det()-1-c*(x*x+y*y))==0;counts['symbolic']+=1
    # Smooth ideal sinusoidal proposal: pi in [3.14,3.15] suffices
    # to certify opposite determinant signs at stationary points.
    k_lo=2*F(314,100)/F(36,1000);k_hi=2*F(315,100)/F(36,1000)
    H=F(8,10);A=F(22,100000);B=F(18,100000);eta=F(1,4)
    assert 1-eta*(H+A+B)*A*k_lo*k_lo<0
    assert 1-eta*(H+A+B)*B*k_lo*k_lo<0
    assert 1-eta*(H-A+B)*B*k_lo*k_lo<0
    assert 1+eta*(H-A+B)*A*k_lo*k_lo>0
    assert (A+B)*k_hi<F(15,100);counts['symbolic']+=5
    print(counts,'total',sum(counts.values()),'warm_nodes',warm,'cold_nodes_excluding_initial',cold,'retained_reads',reads,'resident_terms',sum(map(len,cache)))

if __name__=='__main__':run()
