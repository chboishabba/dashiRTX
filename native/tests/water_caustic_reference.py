"""Finite water/optics control. Exact integer implementation model, independent mpmath optics."""
from math import isqrt
from random import Random
from collections import defaultdict
from bisect import bisect_right
import mpmath as mp
import sympy as sp
Q=1<<20
mp.mp.dps=60

def facet(j,dx,D,h0,h1,a=3,b=4):
    dh=h1-h0
    n=(b*b*dx*dx+(b*b-a*a)*dh*dh)*Q*Q
    l=isqrt(n);u=l+(l*l!=n)
    p=[];err=0
    for k,h in enumerate((h0,h1)):
        vals=[((D+h)*dh*(r-a*dx*Q),dx*r+a*dh*dh*Q) for r in (l,u)]
        x=(j+k)*dx
        lo=x+min(v//d for v,d in vals);hi=x+max(-(-v//d) for v,d in vals)
        p.append(lo);err=max(err,hi-lo)
    def refl(n0,n1,d0,d1):
        lo=0 if n0<=0<=n1 else min(abs(n0),abs(n1))
        hi=max(abs(n0),abs(n1))
        l=lo*Q//d1;h=min(Q,-(-hi*Q//d0))
        return l*l//Q,-(-h*h//Q)
    s=refl(a*dx*Q-u,a*dx*Q-l,a*dx*Q+l,a*dx*Q+u)
    t=refl(b*b*dx*Q-a*u,b*b*dx*Q-a*l,b*b*dx*Q+a*l,b*b*dx*Q+a*u)
    return tuple(p),err,(Q-(s[1]+t[1]+1)//2,Q-(s[0]+t[0])//2)

def truth(j,dx,D,h0,h1,a=3,b=4):
    p=mp.mpf(h1-h0)/dx;eta=mp.mpf(a)/b
    # Independent vector refraction, not the rational producer formula.
    nx,nz=-p/mp.sqrt(1+p*p),1/mp.sqrt(1+p*p)
    ci=nz;ct=mp.sqrt(1-eta*eta*(1-ci*ci))
    tx=(eta*ci-ct)*nx;tz=-eta+(eta*ci-ct)*nz
    xs=[(j+k)*dx+(D+h)*tx/(-tz) for k,h in enumerate((h0,h1))]
    rs=(eta*ci-ct)/(eta*ci+ct);rp=(ci-eta*ct)/(ci+eta*ct)
    return xs,1-(rs*rs+rp*rp)/2

def seg(a,b,l,h):
    if a==b:return (Q,Q) if l<=a<h else (0,0)
    v=max(0,min(max(a,b),h)-max(min(a,b),l))*Q;d=abs(a-b)
    return v//d,-(-v//d)

def mass(f,l,h):
    (a,b),e,(t,u)=f
    lo=0 if l+e>=h-e else seg(a,b,l+e,h-e)[0]
    return lo*t,seg(a,b,l-e,h+e)[1]*u

def support(f,edges):
    p,e,_=f
    return range(max(0,bisect_right(edges,min(p)-e)-1),min(len(edges)-1,bisect_right(edges,max(p)+e)))

def accum(fs,edges):
    out=[[0,0] for _ in edges[1:]]
    for f in fs:
        for j in support(f,edges):
            for k,v in enumerate(mass(f,*edges[j:j+2])):out[j][k]+=v
    return out

def run():
    rng=Random(369);checks=0;incidences=0;cold=0
    for _ in range(1000):
        dx=rng.randrange(100,10000);D=rng.randrange(dx,10*dx);h0,h1=[rng.randrange(-dx//10,dx//10+1) for _ in range(2)]
        a,b=rng.choice([(1,2),(3,4),(15,16),(2,3)])
        f=facet(0,dx,D,h0,h1,a,b);xs,t=truth(0,dx,D,h0,h1,a,b)
        p,e,(tl,th)=f
        assert all(x- mp.mpf('1e-48')<=v<=x+e+mp.mpf('1e-48') for x,v in zip(p,xs));checks+=1
        assert mp.mpf(tl)/Q<=t+mp.mpf('1e-48') and t<=mp.mpf(th)/Q+mp.mpf('1e-48');checks+=1
        for _ in range(4):
            l=rng.randrange(-dx,2*dx);h=l+rng.randrange(1,dx)
            exact=t*max(0,min(max(xs),h)-max(min(xs),l))/abs(xs[1]-xs[0])
            lo,hi=mass(f,l,h)
            assert mp.mpf(lo)/(Q*Q)<=exact+mp.mpf('1e-48') and exact<=mp.mpf(hi)/(Q*Q)+mp.mpf('1e-48');checks+=1
    for _ in range(40):
        n=81;dx=1000;D=10000;edges=list(range(-5000,n*dx+5001,100))
        r=[0]*n;l=[0]*n
        for j in rng.sample(range(n),5):r[j]=rng.randrange(-100,101)
        for j in rng.sample(range(n),5):l[j]=rng.randrange(-100,101)
        inv=(sum(r)+sum(l),sum(r)-sum(l),2*sum(x*x for x in r+l))
        h=[a+b for a,b in zip(r,l)];fs=[facet(j,dx,D,h[j],h[(j+1)%n]) for j in range(n)];out=accum(fs,edges)
        for _ in range(9):
            r=r[-1:]+r[:-1];l=l[1:]+l[:1];v=[a+b for a,b in zip(r,l)]
            assert inv==(sum(r)+sum(l),sum(r)-sum(l),sum(x*x+y*y for x,y in zip(v,[a-b for a,b in zip(r,l)])));checks+=1
            dirty={k for j in range(n) if h[j]!=v[j] for k in (j,(j-1)%n)}
            for j in dirty:
                new=facet(j,dx,D,v[j],v[(j+1)%n])
                for sign,f in [(-1,fs[j]),(1,new)]:
                    for k in support(f,edges):
                        incidences+=1
                        for z,m in enumerate(mass(f,*edges[k:k+2])):out[k][z]+=sign*m
                fs[j]=new
            ref=[facet(j,dx,D,v[j],v[(j+1)%n]) for j in range(n)]
            cold+=sum(len(support(f,edges)) for f in ref)
            assert fs==ref and out==accum(ref,edges);checks+=1
            h=v
    r,l=sp.symbols('r l');assert sp.expand((r+l)**2+(r-l)**2-2*(r*r+l*l))==0;checks+=1
    print(dict(checks=checks,facet_fixtures=1000,frames=360,local_incidences=incidences,cold_incidences=cold))

if __name__=='__main__':run()
