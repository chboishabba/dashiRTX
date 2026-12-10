"""Finite spectral response and radix optical-delay model; not native/GPU evidence."""
import numpy as np
import sympy as sp
from functools import lru_cache
from collections import Counter


def radix_selected(a, outputs):
    """Canonical shared coefficient DAG, LSB delay decimation, selected frequency cache."""
    a = np.asarray(a, complex)
    nodes, ids = [], {}
    def intern(key):
        if key not in ids:
            ids[key] = len(nodes); nodes.append(key)
        return ids[key]
    def build(v):
        if len(v) == 1: return intern((1,complex(v[0])))
        assert len(v)%3 == 0
        return intern((len(v), *(build(v[r::3]) for r in range(3))))
    root=build(a); counts=Counter()
    @lru_cache(None)
    def query(node,k):
        counts['queries']+=1
        n,*parts=nodes[node]
        if n==1:return parts[0]
        counts['edges']+=3
        return sum(np.exp(2j*np.pi*k*r/n)*query(child,k%(n//3)) for r,child in enumerate(parts))
    out=np.array([query(root,int(k)%len(a)) for k in outputs])
    return out,len(nodes),dict(counts)


def spectral_material(diag, factors, corrections, den, source):
    """Energy per bin. Integer numerator. Sparse corrections may be signed."""
    n=len(diag); col=list(diag)
    assert den>0 and len(source)==n and all(v>=0 for v in diag+source)
    for l,r in factors:
        assert len(l)==len(r)==n and all(v>=0 for v in l+r)
        for j in range(n):col[j]+=sum(l)*r[j]
    for (i,j),d in corrections.items():
        assert 0<=i<n and 0<=j<n
        base=(diag[j] if i==j else 0)+sum(l[i]*r[j] for l,r in factors)
        assert base+d>=0
        col[j]+=d
    assert all(0<=v<=den for v in col)
    out=[diag[i]*source[i] for i in range(n)]
    for l,r in factors:
        s=sum(x*y for x,y in zip(r,source))
        for i in range(n):out[i]+=l[i]*s
    for (i,j),d in corrections.items():out[i]+=d*source[j]
    assert min(out)>=0 and sum(out)<=den*sum(source)
    return out


def main():
    rng=np.random.default_rng(369); nchecks=0
    # Symbolic ring identities, same finite algebra as the Agda consumer.
    a,b,da,db,x,p,q,k,j,dk,m,r=sp.symbols('a b da db x p q k j dk m r')
    assert sp.expand((b+db)*(a+da)*x-(b*a*x+db*a*x+(b+db)*da*x))==0
    assert sp.expand((k+j*dk)*(p-q)-(k*(p-q)+j*dk*(p-q)))==0
    assert sp.expand(k*(3*m+r)-(3*k*m+k*r))==0
    assert sp.expand(2*p*q-(p*p+q*q-(p-q)**2))==0
    # Low rank plus sparse signed correction, checked against dense reference.
    for _ in range(300):
        n=int(rng.integers(3,25)); diag=rng.integers(0,30,n).tolist()
        factors=[(rng.integers(0,5,n).tolist(),rng.integers(0,5,n).tolist()) for _ in range(3)]
        dense=np.diag(np.array(diag,dtype=object))
        for l,r in factors:dense+=np.outer(np.array(l,dtype=object),np.array(r,dtype=object))
        corr={}
        for _ in range(5):
            i,j=map(int,rng.integers(0,n,2)); corr[i,j]=int(rng.integers(-int(dense[i,j]),5))
        for (i,j),d in corr.items():dense[i,j]+=d
        den=max(1,max(dense.sum(axis=0)))
        for _ in range(5):
            src=rng.integers(0,100,n).tolist();out=spectral_material(diag,factors,corr,den,src)
            assert out==list(dense@np.array(src,dtype=object));nchecks+=1
    refusals=0
    for args in [([0,0],[],{(0,1):-1},10,[1,1]),([0,0],[([5,5],[2,2])],{},10,[1,1])]:
        try:spectral_material(*args)
        except AssertionError:refusals+=1
        else:raise AssertionError('invalid material accepted')
    # Selected cyclic Fourier frequencies, exact target compared to numpy.
    queries=0
    for d in range(1,8):
        n=3**d
        for _ in range(8):
            data=rng.normal(size=n)+1j*rng.normal(size=n);ks=rng.integers(0,n, min(n,31));v,_,_=radix_selected(data,ks)
            assert np.max(abs(v-(np.fft.ifft(data)*n)[ks]))<2e-10;queries+=len(ks)
    # Repeated grammar with 3^8 coefficients, selected output costs.
    n=3**8;data=np.tile(np.array([1,2j,-1,2,0,1j,-2,1,3]),n//9);ks=np.arange(81)*81
    v,dag,work=radix_selected(data,ks);assert np.max(abs(v-(np.fft.ifft(data)*n)[ks]))<2e-9
    # Delay-grid detuning: keep original carrier phase, quantize only detuning.
    # A physical delay is not intrinsically cyclic. Here choose a finite
    # alias-free grid for the occupied delay interval and matching FFT samples.
    cases=0; pair_checks=0
    for _ in range(100):
        n=81; step=0.015; delay=rng.uniform(0,(n-1)*step,20); amp=rng.normal(size=20)+1j*rng.normal(size=20); k0=22.; ks=np.arange(n)*2*np.pi/(n*step)
        carrier=amp*np.exp(1j*k0*delay); index=np.rint(delay/step).astype(int); bins=np.zeros(n,complex);np.add.at(bins,index,carrier)
        approx,_,_=radix_selected(bins,range(n));true=np.exp(1j*ks[:,None]*delay)@carrier
        err=ks*np.sum(abs(carrier)*abs(delay-index*step))
        assert np.all(abs(true-approx)<=err+1e-10);cases+=n
        detector=rng.uniform(0,1,n); detector/=detector.sum(); observed=detector@abs(true)**2
        path_pair=(carrier[:,None]*carrier.conj()[None,:])*np.sum(detector[:,None,None]*np.exp(1j*ks[:,None,None]*(delay[:,None]-delay[None,:])),axis=0)
        assert abs(observed-path_pair.sum())<1e-9;pair_checks+=1
        assert abs(detector@(abs(true)**2-abs(approx)**2)) <= detector@(2*abs(approx)*err+err**2)+1e-8
    print('symbolic identities 4; material dense comparisons',nchecks,'refusals',refusals,'selected Fourier outputs',queries,'delay bounds',cases,'detector pair identities',pair_checks)
    print('shared grammar: N',len(data),'outputs',len(ks),'DAG nodes',dag,'query work',work)
    print('direct dense selected terms',len(data)*81)

if __name__=='__main__': main()


def chirp_bound(hs,hr,offset,z,wavelength):
    R=np.linalg.norm([*offset,z]);a=np.linalg.norm(np.array(hs)+hr)/R;b=1-a;q=2*np.pi*R/wavelength;u=np.array(offset)/R
    assert a<.5
    amp=(3*a*a/b**4+a*a/b)+(6*a*a/b**5+1.5*a*a/b)/q
    bound=amp+(abs(complex(1/q,-1))+abs(complex(-3/q,2))*a)*min(2,q*a**3/(2*b))
    return R,q,u,bound


def chirp_checks():
    rng=np.random.default_rng(633);checks=0;folds=0
    a,b,c,x,y,fx,fy,ax,ay,t=sp.symbols('a b c x y fx fy ax ay t')
    Q=sp.Matrix([[a,b],[b,c]]);p=sp.Matrix([ax,ay]);v=sp.Matrix([x,y]);f=sp.Matrix([fx,fy]);z=p+t*v
    assert sp.expand(f.dot(z)+z.dot(Q*z)-(f.dot(p)+p.dot(Q*p)+t*(f+2*Q*p).dot(v)+t*t*v.dot(Q*v)))==0
    for _ in range(300):
        hs=rng.uniform(.00001,.04,2);hr=rng.uniform(.00001,.04,2);o=rng.uniform(-10,10,2);z=rng.uniform(2,20);wl=10**rng.uniform(-7,-2)
        R,q,u,bound=chirp_bound(hs,hr,o,z,wl);Q=np.eye(2)-np.outer(u,u);s=rng.uniform(-1,1,(81,2))*hs/R;r=rng.uniform(-1,1,2)*hr/R;d=r-s;l=d@u;tn=np.sqrt(1+2*l+(d*d).sum(axis=1));H=np.einsum('ni,ij,nj->n',d,Q,d);e=H/(tn+1+l)
        exact=(1/(q*tn**3)-1j/tn**2)*np.exp(1j*q*e);pred=(complex(1/q,-1)+complex(-3/q,2)*l)*np.exp(1j*q*H/2)
        assert max(abs(exact-pred))<=bound+1e-10
        sep=np.exp(1j*q*(r@Q@r)/2)*np.exp(1j*q*np.einsum('ni,ij,nj->n',s,Q,s)/2)*np.exp(-1j*q*(s@Q@r))
        assert max(abs(sep-np.exp(1j*q*H/2)))<1e-9;checks+=len(s)
    for _ in range(100):
        Q=rng.normal(size=(2,2));Q=(Q+Q.T)/2;f=rng.normal(size=2)*100;p=rng.uniform(-1,1,2);v=rng.uniform(-1,1,(81,2));z=p+v/3
        lhs=np.exp(1j*(z@f+np.einsum('ni,ij,nj->n',z,Q,z)))
        rhs=np.exp(1j*(p@f+p@Q@p))*np.exp(1j*(v@((f+2*Q@p)/3)+np.einsum('ni,ij,nj->n',v,Q/9,v)))
        assert max(abs(lhs-rhs))<1e-12;folds+=len(v)
    print('chirp kernel/separation comparisons',checks,'child phase comparisons',folds)
    for wl in [1e-3,550e-9,400e-9]:
        for h in [.001,.004]:
            R,q,u,e=chirp_bound([h]*2,[h]*2,[10.,0.],10.,wl)
            print('wavelength',wl,'halfwidth',h,'chirp bound',e)

if __name__=='__main__':chirp_checks()
