"""Independent boundary perturbation and ordered flux tests."""
from random import Random
from caustic_flow_reference import prefix
import sympy as s


def run():
    rng=Random(369); checks=0
    for _ in range(5000):
        n=rng.randrange(100); shift=rng.randrange(-15,16); err=rng.randrange(15)
        l=rng.randrange(-20,n*n+20); h=l+rng.randrange(1,200)
        lo=0 if l+err>=h-err else prefix(n,shift,h-err)-prefix(n,shift,l+err)
        hi=prefix(n,shift,h+err)-prefix(n,shift,l-err)
        truth=sum(l<=x*x+shift+rng.randrange(-err,err+1)<h for x in range(-n,n+1))
        assert lo<=truth<=hi;checks+=1
    for _ in range(200):
        u=[rng.randrange(100) for _ in range(81)]; f=[x*x//200 for x in u]
        v=[u[i]+f[i-1]-f[i] for i in range(81)]
        for k in (3,9,27,81):
            m=[sum(u[a:a+k]) for a in range(0,81,k)]; out=f[k-1::k]
            assert [x+out[j-1]-out[j] for j,x in enumerate(m)]==[sum(v[a:a+k]) for a in range(0,81,k)];checks+=1
    def step(u):
        f=[x*x//16 for x in u];return sum(u[:3])+f[-1]-f[2]
    a=[0,4,8,4,4,4]; b=[8,4,0,4,4,4]
    assert sorted(a[:3])==sorted(b[:3]) and step(a)==9 and step(b)==13;checks+=1
    # Exact stress tensor: for three equal-volume vectors, n Q - m m^T
    # equals sum over pairs of outer products of velocity differences.
    U=[s.Matrix(3,1,s.symbols(f'u{i}0 u{i}1 u{i}2')) for i in range(3)]
    M=sum(U,s.zeros(3,1)); Q=sum((u*u.T for u in U),s.zeros(3)); R=sum(((U[i]-U[j])*(U[i]-U[j]).T for i in range(3) for j in range(i+1,3)),s.zeros(3))
    assert (3*Q-M*M.T-R).applyfunc(s.expand)==s.zeros(3);checks+=1
    print(dict(assertions=checks,perturbed_bins=5000,resident_boundary_steps=800,permutation_obstruction=1,tensor_identity=1))

if __name__=='__main__':run()
