"""Independent coherent radix moment controls; not native execution."""
import numpy as np
from itertools import product
from math import comb, factorial, pi
from functools import lru_cache
rng=np.random.default_rng(369)
d=10;n=d+1
T=[np.array([[comb(p,i)*off**(p-i)/3**i if i<=p else 0 for i in range(n)] for p in range(n)]) for off in [-2/3,0,2/3]]
checks=edits=queries=observations=0;maxerr=0.;maxratio=0.;cache_count=0;fine_count=0
for trial in range(60):
    dep=1+trial%4;side=3**dep
    nodes=[complex(*rng.normal(size=2)) for _ in range(4)]
    ids=list(range(4))
    for h in range(dep):
        new=[]
        for _ in range(3):
            new.append(len(nodes));nodes.append(tuple(int(v) for v in rng.choice(ids,9)))
        ids+=new
    root=ids[-1]
    @lru_cache(None)
    def block(i,h):
        node=nodes[i]
        if not h:
            assert isinstance(node,complex);v=np.zeros((n,n),complex);v[0,0]=node;return v,abs(node)
        cs=[i]*9 if isinstance(node,complex) else node
        m=np.zeros((n,n),complex);l=0.
        for k,j in enumerate(cs):
            b,w=block(j,h-1);m+=T[k%3]@b@T[k//3].T/9;l+=w/9
        return m,l
    def dense(i,h):
        node=nodes[i]
        if isinstance(node,complex):return np.full((3**h,3**h),node)
        return np.block([[dense(node[3*y+x],h-1) for x in range(3)] for y in range(3)])
    grid=dense(root,dep)
    def direct(g):
        u=(2*np.arange(len(g))+1)/len(g)-1;v=u[None,:]**np.arange(n)[:,None]
        return v@g.T@v.T/g.size
    def check(m,l,g):
        global checks,maxerr
        err=float(np.max(abs(m-direct(g))));maxerr=max(maxerr,err);assert err<2e-12
        assert abs(l-np.mean(abs(g)))<2e-12;checks+=n*n
    m,l=block(root,dep);check(m,l,grid)
    cache_count+=block.cache_info().currsize;fine_count+=grid.size
    for j in range(5):
        h=int(rng.integers(dep+1));s=3**h;x=int(rng.integers(side//s))*s;y=int(rng.integers(side//s))*s
        i=root;w=side;xx=x;yy=y
        while w>s:
            w//=3;node=nodes[i]
            if not isinstance(node,complex):i=node[3*(yy//w)+xx//w]
            xx%=w;yy%=w
        check(*block(i,h),grid[y:y+s,x:x+s]);queries+=1
    # signed update to the retained root moment; compare each against dense independent replay
    for _ in range(6):
        x,y=rng.integers(side,size=2);new=complex(*rng.normal(size=2));old=grid[y,x];grid[y,x]=new
        u=(2*x+1)/side-1;v=(2*y+1)/side-1
        m=m+(new-old)*np.outer(u**np.arange(n),v**np.arange(n))/side**2
        l+=(abs(new)-abs(old))/side**2;check(m,l,grid);edits+=1
    # Chirp from stored raw moments, same normalized finite RS target.
    z=10.;lam=0.001;q=2*pi*z/lam;a=np.array([.001,.001]);b=np.array([.001,.001]);t=q*a*b
    span=sum((a+b)**2);base=1/q+span/(1+span)+min(2,q*span**2/8)
    degree=2;tail=sum(t)**(degree+1)/factorial(degree+1);ce=base+tail
    ch=0.5*q*a*a;order=3;ct=sum(ch)**(order+1)/factorial(order+1)
    moments={(p,k):sum((1j*ch[0])**i*(1j*ch[1])**j/factorial(i)/factorial(j)*m[p+2*i,k+2*j] for i in range(order+1) for j in range(order+1-i)) for p in range(degree+1) for k in range(degree+1-p)}
    u=(2*np.arange(side)+1)/side-1;X,Y=np.meshgrid(u,u);src=np.stack([X.ravel(),Y.ravel()],1);field=grid.ravel()/grid.size
    for _ in range(8):
        uv=rng.uniform(-1,1,2)
        got=-1j*np.exp(.5j*q*sum((uv*b)**2))*sum((-1j*t[0]*uv[0])**p*(-1j*t[1]*uv[1])**k/factorial(p)/factorial(k)*v for (p,k),v in moments.items())
        ds=np.sum((src*a-uv*b)**2,axis=1);rr=np.sqrt(1+ds)
        exact=np.sum(field*np.exp(1j*q*ds/(rr+1))*(1/(q*rr**3)-1j/rr**2))
        bound=(ce+ct*(1+ce))*l;ratio=abs(got-exact)/bound;maxratio=max(maxratio,float(ratio));assert ratio<=1+1e-10;observations+=1
print(dict(moment_coefficients=checks,subsection_queries=queries,edits=edits,detectors=observations,max_moment_error=maxerr,max_detector_bound_ratio=maxratio,initial_summary_blocks=cache_count,represented_texels=fine_count))
# High-depth one uniform node: depth+1 summaries, not 9**depth texels.
for dep in [8,12]:
    m=np.zeros((n,n),complex);m[0,0]=1
    for h in range(dep):m=sum(T[x]@m@T[y].T/9 for x,y in product(range(3),repeat=2))
    assert abs(m[0,0]-1)<1e-13
    assert abs(m[2,0]-(1-9**(-dep))/3)<1e-12
    print(dict(depth=dep,summary_blocks=dep+1,represented_texels=9**dep))
