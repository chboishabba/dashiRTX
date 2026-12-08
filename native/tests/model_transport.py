# Deterministic independent scalar model, not a Rust execution receipt.
import random
from fractions import Fraction as F
r=random.Random(7128); Q=65536
rows=0; dense_rows=0; comparisons=0; errors=0; changes=0
for case in range(100):
 n=24; d=8
 E=[r.randrange(65536) for _ in range(n)]
 K=[[0]*n for _ in range(n)]
 for i in range(n):
  for j in r.sample([x for x in range(n) if x!=i],3): K[i][j]=r.randrange(1,10000)
 def dense():
  x=[E.copy()]
  for _ in range(d): x.append([E[i]+sum(K[i][j]*x[-1][j] for j in range(n))//Q for i in range(n)])
  return x
 L=dense()
 for step in range(12):
  emit=set(); changedrows=set()
  if step%2==0:
   i=r.randrange(n); E[i]=r.randrange(65536); emit.add(i)
  else:
   i=r.randrange(n); j=r.randrange(n)
   if i!=j: K[i][j]=0 if K[i][j] else min(2000,32768-sum(K[i])); changedrows.add(i)
  changed={i for i in emit if L[0][i]!=E[i]}
  for i in changed:L[0][i]=E[i]
  for l in range(1,d+1):
   dirty=emit|changedrows|{i for i in range(n) if any(K[i][j] for j in changed)}
   changed=set()
   for i in dirty:
    rows+=1; z=E[i]+sum(K[i][j]*L[l-1][j] for j in range(n))//Q
    if z!=L[l][i]:L[l][i]=z;changed.add(i)
  D=dense(); assert L==D; comparisons+=n*(d+1); dense_rows+=n*d; changes+=1
  q=max(map(sum,K)); tail=(max(E)*Q+Q-q-1)//(Q-q)
  for _ in range(d+1): tail=(tail*q+Q-1)//Q
  bound=tail+(Q+Q-q-1)//(Q-q) if q else 0
  x=[float(z) for z in E]
  for _ in range(80):x=[E[i]+sum(K[i][j]*x[j] for j in range(n))/Q for i in range(n)]
  assert max(abs(x[i]-L[-1][i]) for i in range(n))<=bound+1e-7;errors+=n
sphere=0
for _ in range(20000):
 a=[r.randrange(-10,11) for _ in range(3)]; b=[r.randrange(-10,11) for _ in range(3)]; c=[r.randrange(-10,11) for _ in range(3)]; rad=r.randrange(1,8)
 if a==b:continue
 d=[y-x for x,y in zip(a,b)]; q=[y-x for x,y in zip(a,c)]
 dot=lambda x,y:sum(a*b for a,b in zip(x,y)); k=dot(q,q)-rad*rad; end=[x-y for x,y in zip(c,b)]; ek=dot(end,end)-rad*rad; dd=dot(d,d); qd=dot(q,d)
 actual=k<0 or ek<0 or (0<qd<dd and dd*k<=qd*qd)
 t=F(qd,dd); f=lambda t:sum((F(x)+t*y-z)**2 for x,y,z in zip(a,d,c))-rad*rad
 if t<=0: expected=f(F(0))<0
 elif t>=1: expected=f(F(1))<0
 else: expected=f(t)<=0
 assert actual==expected;sphere+=1
print(dict(transitions=changes,layer_equalities=comparisons,sparse_rows=rows,dense_rows=dense_rows,infinite_bound_checks=errors,sphere_segments=sphere))
