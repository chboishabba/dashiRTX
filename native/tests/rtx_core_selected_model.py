"""Independent original mixed-radix stage index and RTX aligned consumer model."""
from functools import lru_cache
import numpy as np
from math import pi


def selected(x,radices,outputs,inverse=False,budget=16000000):
    n=len(x);assert np.prod(radices,dtype=int)==n
    def gather(base,stride,rs):
        if not rs:return [base]
        return [i for j in range(rs[0]) for i in gather(base+j*stride,stride*rs[0],rs[1:])]
    g=gather(0,1,radices);stages=[];span=1
    for r in radices[::-1]:span*=r;stages.append((span,r))
    roots=np.exp((1 if inverse else -1)*2j*pi*np.arange(n)/n);states=0;edges=0
    @lru_cache(None)
    def rec(level,i):
        nonlocal states,edges
        if states>=budget:raise ValueError('budget')
        states+=1
        if level==0:return x[g[i]]
        span,r=stages[level-1];m=span//r;base=i//span*span;k=i%span;edges+=r
        v=sum(rec(level-1,base+j*m+k%m)*roots[(j*k*(n//span))%n] for j in range(r))
        return v/n if inverse and span==n else v
    return np.array([rec(len(stages),k) for k in outputs]),states,edges


def main():
    rng=np.random.default_rng(369);checks=0;delay=0;chirp=0
    for rs in [[],[3],[3,3],[3,3,3],[2,3,5],[9,3],[3,9],[3]*6]:
        n=int(np.prod(rs,dtype=int));x=rng.normal(size=n)+1j*rng.normal(size=n)
        for inverse in [False,True]:
            for _ in range(8):
                outputs=rng.integers(0,n,min(n,23)).tolist();v,states,edges=selected(x,rs,outputs,inverse)
                expected=np.fft.ifft(x) if inverse else np.fft.fft(x)
                assert max(abs(v-expected[outputs]))<1e-9;checks+=len(outputs)
    try:selected(np.ones(9),[3,3],[0],budget=1)
    except ValueError:pass
    else:raise AssertionError('budget refusal')
    for _ in range(100):
        n=81;origin=1.;step=.015;k0=1000.;L=rng.uniform(origin,origin+(n-1)*step,40);a=rng.normal(size=40)+1j*rng.normal(size=40)
        j=np.rint((L-origin)/step).astype(int);grid=np.zeros(n,complex);np.add.at(grid,j,a*np.exp(1j*k0*L))
        k=rng.integers(-40,41,17);delta=2*pi*k/(n*step);v,_,_=selected(grid,[3]*4,(-k%n).tolist());v*=np.exp(1j*delta*origin)
        exact=np.exp(1j*(k0+delta[:,None])*L)@a;bound=abs(delta)*np.sum(abs(a)*abs(L-(origin+j*step)))
        assert np.all(abs(v-exact)<=bound+1e-10);delay+=len(k)
    for _ in range(60):
        n=27;xx=(2*np.arange(n)+1)/n-1;x,y=np.meshgrid(xx,xx);a=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n));f=rng.uniform(-100,100,2);q=rng.uniform(-50,50,3);p=a*np.exp(1j*(f[0]*x+f[1]*y+q[0]*x*x+q[1]*x*y+q[2]*y*y))
        pairs=rng.integers(-30,31,(12,2));xs=sorted(set((-pairs[:,0]%n).tolist()));out={}
        for j,weight in enumerate([np.ones_like(x),x,y]):
            cols=np.stack([selected(row,[3]*3,xs)[0] for row in p*weight])
            for i,kx in enumerate(xs):
                ys=sorted(set((-pairs[pairs[:,0]%n==(-kx)%n,1]%n).tolist()));vals=selected(cols[:,i],[3]*3,ys)[0]
                for ky,v in zip(ys,vals):out.setdefault((kx,ky),np.zeros(3,complex))[j]=v/n**2
        for mx,my in pairs:
            v=out[(-mx%n,-my%n)]*np.exp(1j*pi*(mx+my)*(1/n-1));exact=np.array([np.mean(p*w*np.exp(1j*pi*(mx*x+my*y))) for w in [np.ones_like(x),x,y]])
            assert max(abs(v-exact))<1e-10;chirp+=3
    print('selected core stage outputs',checks,'delay error bounds',delay,'aligned chirp coordinates',chirp,'budget refusal passed')

if __name__=='__main__':main()
