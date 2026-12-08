# Deterministic independent adaptive finite-row model, not native timing.
import random
r=random.Random(930); Q=65536
cases=0; cells=0; sparse=0; dense=0; bound_checks=0; refused=0; stalled=0
for trial in range(250):
 n=16; E=[r.randrange(65536) if r.random()<.2 else 0 for _ in range(n)]
 K=[[0]*n for _ in range(n)]
 for i in range(n):
  for j in r.sample([a for a in range(n) if a!=i],2):K[i][j]=r.randrange(1,16000)
 q=max(map(sum,K));ceil=lambda a,b:(a+b-1)//b
 ref=[float(v) for v in E]
 for _ in range(100):ref=[E[i]+sum(K[i][j]*ref[j] for j in range(n))/Q for i in range(n)]
 x=[E[:]];budget=r.randrange(0,150);epsilon=r.choice([0,2,3,10,30,100]); work=0
 def bound():
  if not max(E) or not q:return (0,True)
  tail=ceil(max(E)*Q,Q-q)
  for _ in x:tail=ceil(tail*q,Q)
  a=tail+(ceil(Q,Q-q) if len(x)>1 else 0)
  if len(x)==1:return a,False
  D=max(abs(u-v) for u,v in zip(x[-1],x[-2]))
  return min(a,ceil(q*D+Q,Q-q)),D==0
 while True:
  b,f=bound(); assert max(abs(u-v) for u,v in zip(ref,x[-1]))<=b+1e-7;bound_checks+=n
  if b<=epsilon or f or len(x)>12:break
  if len(x)==1:dirty={i for i in range(n) if any(K[i])}
  else:dirty={i for i in range(n) if any(K[i][j] and x[-1][j]!=x[-2][j] for j in range(n))}
  if len(dirty)>budget-work:refused+=1;break
  y=x[-1][:]
  for i in dirty:y[i]=E[i]+sum(K[i][j]*x[-1][j] for j in range(n))//Q
  direct=[E[i]+sum(K[i][j]*x[-1][j] for j in range(n))//Q for i in range(n)];assert y==direct
  cells+=n;work+=len(dirty);sparse+=len(dirty);dense+=n;x.append(y)
 assert work<=budget;cases+=1;stalled+=bool(f and b>epsilon)
print(dict(cases=cases,layer_equalities=cells,sparse_rows=sparse,dense_rows=dense,bound_checks=bound_checks,budget_refusals=refused,fixed_above_tolerance=stalled))
