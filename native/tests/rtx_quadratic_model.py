"""Independent finite scalar RS model: directional rank 1 vs quadratic rank 6.
Exact-real bounds evaluated in float; not machine enclosures."""
import numpy as np
from math import pi, hypot
import sympy as sp

def bounds(sh,rh,offset,z,wl):
    R=hypot(*offset,z); q=2*pi*R/wl; u=np.array(offset)/R
    a=np.linalg.norm(np.array(sh)+rh)/R; b=1-a
    if a>=.5: return R,q,u,np.inf,np.inf
    A=complex(1/q,-1); amp=a*(2-a)/b**2+a*(3-3*a+a*a)/(q*b**3)
    phi=q*a*a/(2*b)
    e1=amp+abs(A)*min(2,phi)
    e2=(3*a*a/b**4+2*a*a/(2*b))+(6*a*a/b**5+3*a*a/(2*b))/q+amp*min(2,phi)+abs(A)*(phi*phi/2+q*a**3/(2*b))
    return R,q,u,e1,e2

def moments(s,f):
    x,y=s.T; return np.array([np.ones(len(s)),x,y,x*x,x*y,y*y])*f

def polynomial(q,u,s,r):
    d=r-s;l=d@u;return complex(1/q,-1)+complex(-3/q,2)*l+1j*complex(1/q,-1)*q/2*((d*d).sum(axis=-1)-l*l)

def coeffs(q,u,sh,r):
    A=complex(1/q,-1); B=complex(-3/q,2); H=1j*A*q/2
    l=r@u; v=r-u*l
    return np.array([A+B*l+H*(r@r-l*l),-sh[0]*(B*u[0]+2*H*v[0]),-sh[1]*(B*u[1]+2*H*v[1]),H*sh[0]**2*(1-u[0]**2),-2*H*sh[0]*sh[1]*u[0]*u[1],H*sh[1]**2*(1-u[1]**2)])

def cut(sh,rh,offset,z,wl,tol,quadratic):
    todo=[(np.array(sh),np.array(rh),np.array(offset),0,0)]; pairs=rows=rank=0
    while todo:
        s,r,o,sd,rd=todo.pop();pairs+=1
        if pairs>1000000: raise ValueError('budget')
        _,_,_,b1,b2=bounds(s,r,o,z,wl)
        if b1<=tol or (quadratic and b2<=tol):
            rows+=1;rank+=1 if b1<=tol else 6;continue
        axis=np.argmax(r)
        if rd<32 and r[axis]>0 and (sd>=3 or r[axis]>=max(s)):
            h=r.copy();h[axis]/=2
            for sign in [-1,1]:
                d=np.zeros(2);d[axis]=sign*h[axis];todo.append((s,h,o+d,sd,rd+1))
        elif sd<3:
            h=s/3
            for x in [-1,0,1]:
                for y in [-1,0,1]:todo.append((h,r,o-2*h*np.array([x,y]),sd+1,rd))
        else:raise ValueError('unresolved')
    return pairs,rows,rank

def main():
    rng=np.random.default_rng(369); n=0; checks=0; ratio=0; edits=0; folds=0
    # Exact algebra check of the source/receiver split.
    sx,sy,rx,ry,ux,uy=sp.symbols('sx sy rx ry ux uy'); s=sp.Matrix([sx,sy]);r=sp.Matrix([rx,ry]);u=sp.Matrix([ux,uy]);d=r-s
    assert sp.expand(d.dot(d)-d.dot(u)**2-(r.dot(r)-r.dot(u)**2-2*s.dot(r-u*r.dot(u))+s.dot(s)-s.dot(u)**2))==0
    for _ in range(600):
        sh=rng.uniform(.00001,.2,2);rh=rng.uniform(.00001,.2,2);o=rng.uniform(-15,15,2);z=rng.uniform(3,20);wl=10**rng.uniform(-3,0)
        R,q,u,b1,b2=bounds(sh,rh,o,z,wl)
        s=rng.uniform(-1,1,(81,2));r=rng.uniform(-1,1,2)*rh/R; sn=s*sh/R;d=r-sn;l=d@u;t=np.sqrt(1+2*l+(d*d).sum(axis=1));e=((d*d).sum(axis=1)-l*l)/(t+1+l)
        exact=(1/(q*t**3)-1j/t**2)*np.exp(1j*q*e);p=polynomial(q,u,sn,r)
        assert np.max(abs(exact-p))<=b2+1e-12;assert np.max(abs(exact-complex(1/q,-1)))<=b1+1e-12;n+=len(s)
        f=(rng.normal(size=len(s))+1j*rng.normal(size=len(s)))*np.exp(-1j*q*(sn@u));m=moments(s,f).mean(axis=1);co=coeffs(q,u,sh/R,r)
        assert abs(co@m-np.mean(p*f))<1e-10;checks+=1
        j=int(rng.integers(len(s)));delta=complex(.3,-.2);f[j]+=delta
        assert np.max(abs(m+moments(s[j:j+1],np.array([delta]))[:,0]/len(s)-moments(s,f).mean(axis=1)))<1e-12;edits+=6
    # Affine child moment fold, including oscillating carrier.
    for _ in range(100):
        f=rng.uniform(-500,500,2);x=(2*np.arange(27)+1)/27-1;s=np.array([(i,j) for j in x for i in x]);w=rng.normal(size=len(s))+1j*rng.normal(size=len(s)); direct=moments(s,w*np.exp(1j*(s@f))).mean(axis=1); total=np.zeros(6,complex)
        for j in range(3):
            for i in range(3):
                off=np.array([i-1,j-1])*2/3;idx=(np.abs(s[:,0]-off[0])<1/3)&(np.abs(s[:,1]-off[1])<1/3);v=(s[idx]-off)*3
                m=moments(v,w[idx]*np.exp(1j*(v@(f/3)))).mean(axis=1);a,b=off;c=1/3
                total+=np.exp(1j*(f@off))/9*np.array([m[0],a*m[0]+c*m[1],b*m[0]+c*m[2],a*a*m[0]+2*a*c*m[1]+c*c*m[3],a*b*m[0]+b*c*m[1]+a*c*m[2]+c*c*m[4],b*b*m[0]+2*b*c*m[2]+c*c*m[5]])
        assert np.max(abs(total-direct))<1e-12;folds+=6
    cases=[]
    for h in [.0005,.001,.002,.004,.008]:
        s=[h,h];r=[h,h];o=[10.,0.];z=10.;wl=.001;tol=.001
        a=cut(s,r,o,z,wl,tol,False);b=cut(s,r,o,z,wl,tol,True);cases.append((h,a,b))
    print('kernel',n,'factorization',checks,'signed edit coordinates',edits,'child fold coordinates',folds);print('half width | rank1 pairs,rows,terms | adaptive rank1/6 pairs,rows,terms');print(*cases,sep='\n')
    return cases
if __name__=='__main__':main()

def complete_observation(h, uv, fields, budget=10000):
    """Source subdivision adds; receiver subdivision selects exactly one child."""
    n=fields.shape[0]; total=0j; error=0.; visited=0; coverage=np.zeros(fields.shape,int)
    todo=[(np.array([0.,0.]),np.array([h,h]),0,0,n,np.array([10.,0.]),np.array([h,h]),np.array(uv),0)]
    while todo:
        sc,sh,x,y,side,rc,rh,v,rd=todo.pop();visited+=1
        if visited>budget:raise ValueError('budget')
        R,q,u,b1,b2=bounds(sh,rh,rc-sc,10.,.001)
        if min(b1,b2)<=.001:
            grid=(2*np.arange(side)+1)/side-1; s=np.array([(i,j) for j in grid for i in grid]);f=fields[y:y+side,x:x+side].ravel();coverage[y:y+side,x:x+side]+=1
            m=moments(s,f*np.exp(-1j*q*((s*sh/R)@u))).mean(axis=1); r=v*rh/R
            rank1=b1<=.001; val=complex(1/q,-1)*m[0] if rank1 else coeffs(q,u,sh/R,r)@m
            scale=10./(.001*R*R)*4*sh[0]*sh[1]
            total+=val*np.exp(1j*(q+q*(r@u)))*scale;error+=(b1 if rank1 else b2)*np.mean(abs(f))*scale
        else:
            axis=int(np.argmax(rh))
            if rd<32 and rh[axis]>0 and (side==1 or rh[axis]>=max(sh)):
                half=rh.copy();half[axis]/=2;sign=1 if v[axis]>=0 else -1;center=rc.copy();center[axis]+=sign*half[axis];child=v.copy();child[axis]=2*v[axis]-sign
                todo.append((sc,sh,x,y,side,center,half,child,rd+1))
            elif side>1:
                half=sh/3; size=side//3
                for j in range(3):
                    for i in range(3):todo.append((sc+2*half*np.array([i-1,j-1]),half,x+i*size,y+j*size,size,rc,rh,v,rd))
            else:raise ValueError('unresolved')
    assert np.all(coverage==1)
    grid=(2*np.arange(n)+1)/n-1;s=np.array([(i,j) for j in grid for i in grid])*h;d=np.array([10.,0.])+np.array(uv)*h-s;r=np.sqrt((d*d).sum(axis=1)+100);k=2*pi/.001
    exact=np.sum((1-1j*k*r)*np.exp(1j*k*r)*10/(2*pi*r**3)*fields.ravel()*4*h*h/(n*n))
    assert abs(total-exact)<=error+1e-10
    return total

def full_checks():
    rng=np.random.default_rng(20261209);count=0
    for h in [.0005,.004,.008]:
        for _ in range(10):
            f=rng.normal(size=(27,27))+1j*rng.normal(size=(27,27));uv=rng.uniform(-1,1,2)
            old=complete_observation(h,uv,f);f[2,1]+=1-.7j;new=complete_observation(h,uv,f);assert old!=new;count+=2
    try:complete_observation(.008,[.5,.5],np.ones((27,27)),budget=1)
    except ValueError as e:assert str(e)=='budget'
    else:raise AssertionError('budget should refuse')
    print('complete physical observations with exact source cover',count,'; budget refusal passed')

if __name__=='__main__':full_checks()
