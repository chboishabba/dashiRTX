"""Independent vacuum TE/TM Maxwell residual and selected-vs-FFT controls."""
import numpy as np
from itertools import product
r=np.random.default_rng(369)
checks=0; maxwell=0.; agreement=0.; counts=[0,0,0]
for n,dx in product([4,8,16,32],[.125,.25,.5,1.,2.]):
 for z in (0.,.1,.7):
  spec=np.zeros((6,n,n),complex); modes=[]
  for j,i in product(range(n),repeat=2):
   if r.random()>.15 and (i,j)!=(0,0):continue
   u=(i if i<=n//2 else i-n)/(n*dx);v=(j if j<=n//2 else j-n)/(n*dx);t=np.hypot(u,v)
   wz=np.sqrt(complex(1-t*t));K=np.array([u,v,wz]);ux,uy=(u/t,v/t) if t else (1,0)
   s=np.array([-uy,ux,0]);p=np.array([wz*ux,wz*uy,-t]);a,b=r.normal(size=2)+1j*r.normal(size=2)
   E=(a*s+b*p)*np.exp(2j*np.pi*z*wz);B=(-a*p+b*s)*np.exp(2j*np.pi*z*wz)
   den=max(1.,np.linalg.norm(E),np.linalg.norm(B));res=max(abs(K@E),abs(K@B),np.linalg.norm(np.cross(K,E)-B),np.linalg.norm(np.cross(K,B)+E))/den
   maxwell=max(maxwell,res);assert res<1e-10
   counts[0 if t<1 else 1 if t==1 else 2]+=1
   spec[:,j,i]=np.r_[E,B];modes.append((i,j,np.r_[E,B]));checks+=1
  grid=np.fft.ifft2(spec,axes=(1,2))*n*n
  for _ in range(16):
   x,y=r.integers(0,n,2);a=sum((v*np.exp(2j*np.pi*(i*x+j*y)/n) for i,j,v in modes),np.zeros(6,complex));b=grid[:,y,x];err=np.max(abs(a-b));agreement=max(agreement,err);assert err<1e-9
print(dict(mode_checks=checks,propagating=counts[0],grazing=counts[1],evanescent=counts[2],endpoint_checks=4*5*3*16,max_normalized_maxwell_residual=maxwell,max_endpoint_difference=agreement))
