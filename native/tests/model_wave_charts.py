from random import Random
from itertools import product
import numpy as np
r=Random(369)
def mul(a,b): return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def add(a,b): return (a[0]+b[0],a[1]+b[1])
def fold(xs):
    a=(0,0)
    for x in xs:a=add(a,x)
    return a
def step(edges,inp,n):
    out=[(0,0)]*n
    for i,j,w in edges:out[j]=add(out[j],mul(w,inp[i]))
    return out
def enumerate_paths(layers,inp):
    histories=[(i,a) for i,a in enumerate(inp)]
    for n,edges in layers:
        histories=[(j,mul(w,a)) for i,a in histories for u,j,w in edges if u==i]
    return [fold(a for j,a in histories if j==k) for k in range(layers[-1][0])]
checks=0
for _ in range(1000):
    width=r.randrange(1,5); inp=[(r.randrange(-2,3),r.randrange(-2,3)) for _ in range(width)]
    layers=[]; states=[inp]
    for _ in range(r.randrange(1,6)):
        n=r.randrange(1,5); edges=[(r.randrange(width),r.randrange(n),(r.randrange(-2,3),r.randrange(-2,3))) for _ in range(r.randrange(0,10))]
        layers.append((n,edges));states.append(step(edges,states[-1],n));width=n
    assert states[-1]==enumerate_paths(layers,inp);checks+=1
    idx=r.randrange(len(layers));n,es=layers[idx]
    es=es+[(0,0,(1,-1))]; changed=layers[:];changed[idx]=(n,es)
    a=states[idx]
    for n,es in changed[idx:]:a=step(es,a,n)
    assert a==enumerate_paths(changed,inp);checks+=1
print('finite graph / edit equalities:',checks)
# Independent direct 2-D DFT matrices vs FFT diagonal propagation.
count=0; maxerr=0.; rng=np.random.default_rng(369)
for h,w in product([2,4,8,16],repeat=2):
    fx=np.exp(-2j*np.pi*np.outer(np.arange(w),np.arange(w))/w)
    fy=np.exp(-2j*np.pi*np.outer(np.arange(h),np.arange(h))/h)
    for dx,dy,lam,z in product([.1,.7],[.2,1.],[.3,1.2],[0.,.2,1.]):
        k=2*np.pi/lam;kx=2*np.pi*np.fft.fftfreq(w,dx);ky=2*np.pi*np.fft.fftfreq(h,dy)
        q=k*k-ky[:,None]**2-kx[None,:]**2
        t=np.exp(1j*z*np.sqrt(q.astype(complex)))
        a=rng.normal(size=(h,w))+1j*rng.normal(size=(h,w))
        direct=fy.conj().T@((fy@a@fx.T)*t)@fx.conj()/(h*w)
        fft=np.fft.ifft2(np.fft.fft2(a)*t)
        e=np.max(np.abs(direct-fft));maxerr=max(maxerr,e);assert e<1e-11
        assert np.linalg.norm(fft)<=np.linalg.norm(a)+1e-11
        count+=1
print('planar direct DFT / FFT controls:',count,'max abs error:',maxerr)
