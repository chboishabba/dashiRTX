"""Independent scalar RS/Fresnel separated moment audit; not Rust execution."""
import math, cmath, random
import numpy as np
rng=random.Random(369)
accepted=refused=points=kernel_checks=0
pair_work=term_work=0
worst=0.; ranks=[]
for case in range(240):
    z=10.; lam=10**rng.uniform(-4,-2); q=2*math.pi*z/lam
    a=np.array([10**rng.uniform(-4.2,-2.5) for _ in range(2)])
    b=np.array([10**rng.uniform(-4.2,-2.5) for _ in range(2)])
    if case%6==0: a*=20; b*=20
    s=float(np.sum((a+b)**2)); t=q*a*b; tau=float(sum(t))
    base=1/q+s/(1+s)+min(2,q*s*s/8); tol=0.003
    degree=0; tail=tau
    while base+tail>tol and degree<32:
        degree+=1; tail*=tau/(degree+1)
    if tau>16 or base+tail>tol:
        refused+=1; continue
    accepted+=1; ranks.append((degree+1)*(degree+2)//2)
    src=np.array([[rng.uniform(-1,1),rng.uniform(-1,1)]for _ in range(64)])
    dst=np.array([[rng.uniform(-1,1),rng.uniform(-1,1)]for _ in range(48)])
    x=np.array([complex(rng.uniform(-1,1),rng.uniform(-1,1)) for _ in src])
    # independent pairwise evaluation of normalized carrier-removed exact RS
    d=dst[:,None,:]*b-src[None,:,:]*a
    d2=np.sum(d*d,axis=2); rr=np.sqrt(1+d2)
    exact=np.exp(1j*q*d2/(rr+1))*(1/(q*rr**3)-1j/rr**2)
    # separate monomial moments, and a separate pairwise approximate kernel control
    ps=np.exp(0.5j*q*np.sum((src*a)**2,axis=1)); pr=np.exp(0.5j*q*np.sum((dst*b)**2,axis=1))
    cross=(dst[:,None,:]*src[None,:,:]*t).sum(axis=2)
    poly=np.ones_like(cross,dtype=complex); term=poly.copy()
    for j in range(1,degree+1):
        term=term*(-1j*cross/j); poly+=term
    approx=-1j*pr[:,None]*ps[None,:]*poly
    assert np.max(np.abs(exact-approx)) <= base+tail+1e-11
    kernel_checks+=exact.size
    out=np.zeros(len(dst),dtype=complex)
    for p in range(degree+1):
        for r in range(degree-p+1):
            moment=np.sum(x*ps*src[:,0]**p*src[:,1]**r)
            out+=(-1j*t[0])**p*(-1j*t[1])**r/(math.factorial(p)*math.factorial(r))*moment*dst[:,0]**p*dst[:,1]**r
    out*= -1j*pr
    assert np.max(np.abs(out-approx@x))<1e-9
    err=np.max(np.abs(out-exact@x)); bound=(base+tail)*sum(abs(x))
    assert err<=bound+1e-9
    worst=max(worst,err/bound); points+=len(dst)
    pair_work+=len(src)*len(dst);term_work+=(len(src)+len(dst))*ranks[-1]
# equal point oppositely phased sources cancel, unlike intensity addition
assert abs((1+0j)+(-1+0j))**2==0
print(dict(accepted=accepted,refused=refused,detectors=points,kernel_checks=kernel_checks,min_rank=min(ranks),max_rank=max(ranks),median_rank=float(np.median(ranks)),max_error_bound_ratio=worst,pairs=pair_work,moment_terms=term_work))
