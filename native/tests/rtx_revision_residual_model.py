"""Independent exact finite residual checks for deferred physical edits."""
from fractions import Fraction as F
from random import Random
r=Random(369)
def solve(t,e):
    n=len(e);a=[[F(i==j)-t[i][j] for j in range(n)]+[e[i]] for i in range(n)]
    for k in range(n):
        p=a[k][k];a[k]=[v/p for v in a[k]]
        for i in range(n):
            if i!=k:
                q=a[i][k];a[i]=[v-q*w for v,w in zip(a[i],a[k])]
    return [row[-1] for row in a]
checks=0
for case in range(160):
    n=8;g=[[F(r.randrange(9),64) if i//4!=j//4 else F(0) for j in range(n)] for i in range(n)]
    rho=[F(r.randrange(1,8),8) for i in range(n)];e=[F(r.randrange(5),4) for i in range(n)]
    t=[[rho[i]*v for v in row] for i,row in enumerate(g)];x=solve(t,e)
    # Keep finite physical input states, no approximate old solution.
    M=max(x);q=max(rho);U=max(e)/(1-q)
    assert all(e[i]<=x[i]<=min(U,e[i]+rho[i]*U) for i in range(n))
    for k in range(5):
        ee=e[:];rr=rho[:];gg=[row[:] for row in g];d=[F(0)]*n
        if k%2==0:
            i=r.randrange(n);ee[i]=F(r.randrange(5),4);rr[i]=F(r.randrange(1,8),8)
            d[i]=abs(ee[i]-e[i])+abs(rr[i]-rho[i])*M
        else:
            i=r.randrange(n);j=r.randrange(4)+(4 if i<4 else 0)
            gg[i][j]=F(0) if g[i][j] else F(1,16);d[i]=rho[i]*M
        tt=[[rr[i]*v for v in row] for i,row in enumerate(gg)]
        y=solve(tt,ee);R=max(d)/(1-max(rr));U=max(ee)/(1-max(rr))
        for i in range(n):
            rad=min(R,d[i]+rr[i]*R)
            assert abs(y[i]-x[i])<=rad
            assert max(x[i]-rad,ee[i])<=y[i]<=min(x[i]+rad,U,ee[i]+rr[i]*U)
            checks+=1
        e,rho,g,t,x=ee,rr,gg,tt,y;M=max(x)
print('revision residual coordinate checks',checks)
