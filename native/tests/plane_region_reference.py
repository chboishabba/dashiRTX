"""Independent regional source cover and conditional smooth-map controls."""
from math import hypot, sqrt, cos, sin, tau, ceil
from random import Random
from plane_water_reference import facet, sample, Q
from plane_clip_reference import integrate
import sympy as S


def summary(f):
    p,e,t,*_=f
    return (tuple(min(v[k] for v in p)-e for k in range(2)),
            tuple(max(v[k] for v in p)+e for k in range(2)),t,1)


def merge(ss):
    return (tuple(min(s[0][k] for s in ss) for k in range(2)),
            tuple(max(s[1][k] for s in ss) for k in range(2)),
            tuple(sum(s[2][k] for s in ss) for k in range(2)),sum(s[3] for s in ss))


class Tree:
    def __init__(self,n,f):
        self.nodes=[];self.leaf={};self.f=f
        def build(x0,x1,y0,y1):
            kids=[];cell=None
            if x1-x0==y1-y0==1:cell=y0*n+x0
            else:
                nx=min(3,x1-x0);ny=min(3,y1-y0)
                for y in range(ny):
                    for x in range(nx):kids.append(build(x0+x*(x1-x0)//nx,x0+(x+1)*(x1-x0)//nx,y0+y*(y1-y0)//ny,y0+(y+1)*(y1-y0)//ny))
            j=len(self.nodes);self.nodes.append([kids,cell,None,None])
            for i in kids:self.nodes[i][2]=j
            if cell is not None:self.leaf[cell]=j
            self.refresh(j);return j
        self.root=build(0,n,0,n)
    def refresh(self,j):
        kids,cell,_,_=self.nodes[j]
        self.nodes[j][3]=merge([self.nodes[i][3] for i in kids] if cell is None else [summary(self.f[2*cell]),summary(self.f[2*cell+1])])
    def edit(self,ids,new):
        dirty=set();visits=0
        for i in ids:
            self.f[i]=new[i];j=self.leaf[i//2]
            while j is not None:
                visits+=1
                if j in dirty:break
                dirty.add(j);j=self.nodes[j][2]
        for j in sorted(dirty):self.refresh(j)
        return visits,len(dirty)
    def pull(self,rect,d):
        stack=[self.root];out=[0,0];nodes=leaves=steps=0
        while stack:
            j=stack.pop();nodes+=1;kids,cell,_,(lo,hi,t,_)=self.nodes[j]
            if any(hi[k]<rect[k][0] or lo[k]>=rect[k][1] for k in range(2)):continue
            if all(lo[k]>=rect[k][0] and hi[k]<rect[k][1] for k in range(2)):
                for k in range(2):out[k]+=t[k]*4**d
            elif cell is None:stack.extend(kids)
            else:
                for i in (2*cell,2*cell+1):
                    leaves+=1;p,e,t,*_=self.f[i];a,b,w,v,_=integrate(p,e,rect,d);steps+=w+v
                    out[0]+=a*t[0];out[1]+=b*t[1]
        return out,(nodes,leaves,steps)


def flat(fs,rect,d):
    out=[0,0];steps=0
    for p,e,t,*_ in fs:
        a,b,w,v,_=integrate(p,e,rect,d);steps+=w+v;out[0]+=a*t[0];out[1]+=b*t[1]
    return out,steps


def smooth(h,p,D,eta):
    r=hypot(*p);theta=__import__('math').atan(r);ct=sqrt(1-eta*eta*sin(theta)**2);ci=cos(theta)
    # Vector Snell formula, independent of native rational root.
    a=ct-eta*ci;down=eta+a*ci
    s=[a*ci*x/down for x in p]
    T=1-(((eta*ci-ct)/(eta*ci+ct))**2+((ci-eta*ct)/(ci+eta*ct))**2)/2
    return [(D+h)*x for x in s],T


def run():
    rng=Random(369);n=27;dx=2000;D=800000;h=sample(n,dx,D,0.)
    fs=[facet(n,j,dx,D,h) for j in range(2*n*n)];tree=Tree(n,fs[:]);checks=0;counts=[0]*5;refresh=[0,0]
    for step in range(12):
        if step:
            i=rng.randrange(n*n);h[i]=max(-500,min(500,h[i]+rng.randrange(-60,61)))
            x=i%n;y=i//n
            dirty=sorted({2*(yy*n+xx)+s for yy in (y,(y+n-1)%n) for xx in (x,(x+n-1)%n) for s in (0,1)})
            new=[facet(n,j,dx,D,h) for j in range(2*n*n)]
            assert all(fs[j]==new[j] for j in range(len(fs)) if j not in dirty);checks+=1
            ids=[j for j in dirty if fs[j][:3]!=new[j][:3]]
            a,b=tree.edit(ids,new);refresh[0]+=a;refresh[1]+=b;fs=new
            cold=Tree(n,fs[:]);assert [v[3] for v in tree.nodes]==[v[3] for v in cold.nodes];checks+=1
        rects=[((-100000,200000),(-100000,200000)),((400000,401000),(400000,401000))]
        for _ in range(12):
            x=rng.randrange(-12000,66000);y=rng.randrange(-12000,66000);w=rng.choice((1000,4000,12000))
            rects.append(((x,x+w),(y,y+w)))
        for j,r in enumerate(rects):
            a,w=tree.pull(r,5);b,c=flat(fs,r,5);assert a==b;checks+=1
            if j>=2:
                for k,v in enumerate((*w,len(fs),c)):counts[k]+=v
            else:assert w[0]==1 and w[1]==0;checks+=1
    print('tree checks',checks,'nodes',len(tree.nodes),'selected nodes,leaf facets,leaf steps,flat facets,flat steps',counts,'refresh discoveries,unique',refresh)
    # Independently test the conditional interpolation bound on sampled
    # quadratic graphs; test both planar orientations with bounded nodal errors.
    checks=0;maxratio=0.
    for _ in range(1000):
        d=rng.randrange(100,1000);D=rng.randrange(d,20*d);a=rng.uniform(-.2,.2);b=rng.uniform(-.2,.2)
        L=0.1/d;c=rng.uniform(-L,L);f=rng.uniform(-L,L);eps=1
        hfun=lambda x,y:a*x+b*y+(c*x*x+f*y*y)/2
        grad=lambda x,y:(a+c*x,b+f*y)
        vs=[(0,0),(d,0),(0,d)] if rng.randrange(2)==0 else [(d,d),(0,d),(d,0)]
        hs=[round(hfun(*v)) for v in vs];sgn=1 if vs[0]==(0,0) else -1
        pp=(sgn*(hs[1]-hs[0])/d,sgn*(hs[2]-hs[0])/d)
        u=rng.random();v=rng.random()
        if u+v>1:u,v=1-u,1-v
        ws=(1-u-v,u,v);x,y=[sum(w*p[k] for w,p in zip(ws,vs)) for k in range(2)]
        hp=sum(w*z for w,z in zip(ws,hs));ht=hfun(x,y);pt=grad(x,y)
        lq=ceil(L*Q);eh=-(-(lq*d*d)//Q)+eps;eg=2*d*lq+-(-(3*eps*Q)//d)
        hb=ceil(max(abs(hfun(*p)) for p in vs)+L*d*d)
        E=eh+-(-((D+hb)*eg)//Q);T=min(Q,12*eg)
        assert abs(ht-hp)<=eh and hypot(pt[0]-pp[0],pt[1]-pp[1])<=eg/Q;checks+=2
        eta=rng.choice((.0625,.5,.75,.9375));a1,t1=smooth(ht,pt,D,eta);a2,t2=smooth(hp,pp,D,eta)
        delta=hypot(a1[0]-a2[0],a1[1]-a2[1]);assert delta<=E+1e-9 and abs(t1-t2)<=T/Q+1e-12;checks+=2
        maxratio=max(maxratio,delta/E)
    print('conditional sampled quadratic checks',checks,'max observed displacement/bound',maxratio)
    u,v,x,y,a,b=S.symbols('u v x y a b')
    assert S.expand((u*(x+a)+v*(y+b))-(u*x+v*y)-(u*a+v*b))==0
    print('symbolic weighted residual check passed')


if __name__=='__main__':run()
