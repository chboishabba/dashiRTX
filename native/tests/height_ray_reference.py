"""Exact rational affine segment oracle and local stencil update control."""
from fractions import Fraction as F
from random import Random


def project(u,base,gain):
    return [base*j+gain*(u[min(j+1,len(u)-1)]-u[max(j-1,0)]) for j in range(len(u))]


def mass(a,b,l,h):
    if a==b:return F(l<=a<h)
    # Independent pullback in source coordinates, retaining reversed branches.
    t=sorted((F(l-a,b-a),F(h-a,b-a)))
    return max(F(0),min(F(1),t[1])-max(F(0),t[0]))


def bound(a,b,l,h,S):
    if a==b:return (S,S) if l<=a<h else (0,0)
    num=max(0,min(max(a,b),h)-max(min(a,b),l))*S; d=abs(a-b)
    return num//d,(num+d-1)//d


def run():
    rng=Random(369); checks=0; segment_evals=0; cold_evals=0
    for _ in range(100):
        n=rng.randrange(2,65); u=[rng.randrange(-20,21) for _ in range(n)]
        base=rng.randrange(1,10);gain=rng.randrange(-10,11);p=project(u,base,gain)
        for _ in range(20):
            j=rng.randrange(n); v=rng.randrange(-20,21);new=u[:];new[j]=v;q=project(new,base,gain)
            nodes=[k for k in range(max(0,j-1),min(n-1,j+1)+1) if max(0,k-1)==j or min(n-1,k+1)==j]
            dirty=sorted(set(k for i in nodes for k in (i-1,i) if 0<=k<n-1))
            assert len(nodes)<=2 and len(dirty)<=4;checks+=1
            assert all(p[i]==q[i] for i in range(n) if i not in nodes);checks+=1
            assert all((p[i],p[i+1])==(q[i],q[i+1]) for i in range(n-1) if i not in dirty);checks+=1
            for _ in range(4):
                l=rng.randrange(-200,401);h=l+rng.randrange(1,100);S=1024
                a=[bound(p[i],p[i+1],l,h,S) for i in range(n-1)];b=[bound(q[i],q[i+1],l,h,S) for i in range(n-1)]
                exact=sum(mass(q[i],q[i+1],l,h) for i in range(n-1))
                cold=tuple(sum(x[k] for x in b) for k in (0,1))
                warm=tuple(sum(x[k] for x in a)+sum(b[i][k]-a[i][k] for i in dirty) for k in (0,1))
                assert warm==cold;checks+=1
                assert F(warm[0],S)<=exact<=F(warm[1],S);checks+=1
                segment_evals+=2*len(dirty);cold_evals+=n-1
            u,p=new,q
    print(dict(assertions=checks,edits=2000,bin_updates=8000,local_segment_evals=segment_evals,cold_segment_evals=cold_evals))

if __name__=='__main__':run()
