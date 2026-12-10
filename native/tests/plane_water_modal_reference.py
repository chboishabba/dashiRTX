"""Separate moving/static accounting and independent modal conservation controls."""
from plane_water_reference import facet, sample, incidences
from math import tau, sqrt, tanh
from fractions import Fraction as F
import numpy as np
import sympy as S

def run():
    n=9;dx=2000;D=800000;edges=list(range(-24000,42001,3000))
    counts=[]
    for t in (0,.002,.004,.006,.008):
        h=sample(n,dx,D,t)
        counts.append(sum(w for j in range(2*n*n) for _,_,w in incidences(facet(n,j,dx,D,h),edges,3)))
    assert counts==[12720,13788,12408,13129,15744]
    print('cold initial',counts[0],'moving',sum(counts[1:]),'static',counts[-1])
    a,b,c,s=S.symbols('a b c s')
    assert S.expand((c*a-s*b)**2+(s*a+c*b)**2-(c*c+s*s)*(a*a+b*b))==0
    for i in range(1,50):
        t=F(i,17);c=(1-t*t)/(1+t*t);s=2*t/(1+t*t)
        a,b=F(i,9),F(17-i,13)
        assert (c*a-s*b)**2+(s*a+c*b)**2==a*a+b*b
    # Different fluid wavenumbers, not the equal-k visual fixture.
    n=27;L=.054;H=.8;g=9.81;cap=.000072
    Y,X=np.mgrid[0:n,0:n];modes=[(1,0,.00022),(0,2,.00009)]
    k=[tau*np.hypot(i,j)/L for i,j,_ in modes]
    w=[sqrt((g*q+cap*q**3)*tanh(q*H)) for q in k]
    assert w[1]>w[0] and abs(w[1]/w[0]-2)>.1
    # For unrounded modal heights the mean and spectral potential energy
    # of traveling waves are constant. This is a floating diagnostic,
    # not a certified nonlinear fluid energy law.
    E=sum((g+cap*q*q)*A*A/2 for q,(_,_,A) in zip(k,modes))
    kk=(tau*np.fft.fftfreq(n,d=L/n))**2
    weight=g+cap*(kk[:,None]+kk[None,:])
    for t in np.linspace(0,.2,41):
        h=sum(A*np.cos(tau*(i*X+j*Y)/n-om*t) for (i,j,A),om in zip(modes,w))
        hhat=np.fft.fft2(h)/n**2
        assert abs(h.mean())<1e-16
        assert abs(np.sum(weight*abs(hhat)**2)-E)<1e-16
        assert np.max(np.abs(np.rint(h/1e-6)*1e-6-h))<=.500000001e-6
    print('mode rotation exact cases 49; modal diagnostic frames 41; frequency rad/s',w)

if __name__=='__main__':run()
