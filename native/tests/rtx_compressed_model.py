from fractions import Fraction as F
from random import Random
from math import floor
r=Random(369)
def direct(h,y,v,t):
    n=0
    while v:
        dt=F((h-y) if v>0 else y,abs(v))
        if dt>=t:
            assert dt!=t
            break
        t-=dt; y=h if v>0 else 0; v=-v; n+=1
    return y+v*t,v,n
checks=0
for _ in range(2000):
    h=r.randrange(2,30); y=r.randrange(1,h); v=r.randrange(-150,151); t=F(r.randrange(1,70),r.randrange(1,20))
    u=y+v*t
    if u%h==0: continue
    n=abs(floor(u/h)); z=u%(2*h); end=min(z,2*h-z)
    assert direct(h,y,v,t)==(end,v*(-1 if n%2 else 1),n)
    checks+=1
print('corridor checks',checks)
for v in [1000,-999]:
    u=1+v*1000; n=abs(floor(F(u,3))); z=u%6
    print('large fixture',v,n,min(z,6-z))
def mv(A,x): return tuple(sum(a*b for a,b in zip(row,x)) for row in A)
def mm(A,B): return tuple(tuple(sum(A[i][k]*B[k][j] for k in range(2)) for j in range(2)) for i in range(2))
I=((F(1),F(0)),(F(0),F(1)))
def power(A,n):
    B=I; work=0
    while n:
        if n&1: B=mm(B,A);work+=1
        n>>=1
        if n: A=mm(A,A);work+=1
    return B,work
for _ in range(500):
    A=tuple(tuple(F(r.randrange(-3,4),16) for _ in range(2)) for _ in range(2)); b=tuple(F(r.randrange(-9,10),8) for _ in range(2));n=r.randrange(60)
    p=I
    for j in range(n): p=mm(p,A)
    assert power(A,n)[0]==p
    a,d=1-A[0][0],1-A[1][1];m,k=A[0][1],A[1][0];det=a*d-m*k
    x=((d*b[0]+m*b[1])/det,(k*b[0]+a*b[1])/det)
    assert tuple(u-v for u,v in zip(x,mv(A,x)))==b
    q=max(sum(map(abs,row)) for row in A); assert q<1
    z=tuple(F(round(v*16),16) for v in x)
    rho=tuple(bi+ai-zi for bi,ai,zi in zip(b,mv(A,z),z))
    assert max(abs(xi-zi) for xi,zi in zip(x,z))<=max(map(abs,rho))/(1-q)
print('power, direct solve, residual checks',500,500,500)
print('million invariant blocks products',power(I,1000000)[1])
