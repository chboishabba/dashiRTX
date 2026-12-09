"""Independent model of spectral pullback, quantizer admission, and selected radix chirp.
Synthetic material fitting is a finite convex response dictionary, not reproduction of the neural papers.
"""
from functools import lru_cache
from fractions import Fraction as F
import numpy as np
import sympy as sp
from math import pi


def fold(field,f,q,allowance,budget):
    n=field.shape[0]; nodes=[]; intern={}
    def node(k):
        if k not in intern: intern[k]=len(nodes);nodes.append(k)
        return intern[k]
    def build(a):
        h=a.shape[0];return node((1,complex(a[0,0]))) if h==1 else node((h,*(build(a[j*h//3:(j+1)*h//3,i*h//3:(i+1)*h//3]) for j in range(3) for i in range(3))))
    root=build(field); visits=0; approx=0
    def charge():
        nonlocal visits
        if visits>=budget:raise ValueError('budget')
        visits+=1
    @lru_cache(None)
    def pure(i,f):
        charge(); n,*cs=nodes[i];out=np.zeros(3,complex)
        if n==1:out[0]=cs[0];return out
        for j,c in enumerate(cs):
            x=(j%3-1)*2/3;y=(j//3-1)*2/3;m=pure(c,tuple(z/3 for z in f));p=np.exp(1j*(f[0]*x+f[1]*y))/9
            out+=p*np.array([m[0],x*m[0]+m[1]/3,y*m[0]+m[2]/3])
        return out
    @lru_cache(None)
    def chirp(i,f,q):
        nonlocal approx
        charge();n,*cs=nodes[i];out=np.zeros(3,complex)
        if n==1:out[0]=cs[0];return out
        if sum(abs(x) for x in q)<=allowance:
            approx+=1;return pure(i,f)
        a,b,c=q
        for j,child in enumerate(cs):
            x=(j%3-1)*2/3;y=(j//3-1)*2/3
            fp=((f[0]+2*a*x+b*y)/3,(f[1]+b*x+2*c*y)/3);qp=tuple(z/9 for z in q)
            if nodes[child][0]==1:fp=(0.,0.);qp=(0.,0.,0.)
            m=chirp(child,fp,qp);p=np.exp(1j*(f[0]*x+f[1]*y+a*x*x+b*x*y+c*y*y))/9
            out+=p*np.array([m[0],x*m[0]+m[1]/3,y*m[0]+m[2]/3])
        return out
    out=chirp(root,tuple(f),tuple(q));return out,visits,approx


def chirp_chart(field,uv,wl,budget=100000):
    h=.001;R=np.sqrt(200.);q=2*pi*R/wl;u=np.array([10/R,0]);s=np.array([h/R]*2);r=s*uv;Q=np.eye(2)-np.outer(u,u);a=np.linalg.norm(2*s);b=1-a
    A=complex(1/q,-1);B=complex(-3/q,2);amp=abs(A)+abs(B)*a
    err=3*a*a/b**4+a*a/b+(6*a*a/b**5+1.5*a*a/b)/q+amp*min(2,q*a**3/(2*b))
    allowance=max(0,.001-err)/(2*amp);err+=amp*allowance
    assert err<=.001
    f=-q*s*(u+Q@r);qq=q/2*np.diag(s)@Q@np.diag(s);m,visits,approx=fold(field,f,[qq[0,0],2*qq[0,1],qq[1,1]],allowance,budget)
    l=u@r;pred=((A+B*l)*m[0]-B*u[0]*s[0]*m[1]-B*u[1]*s[1]*m[2])*np.exp(1j*q*(1+l+r@Q@r/2))
    n=len(field);grid=(2*np.arange(n)+1)/n-1;ss=np.array([(x,y) for y in grid for x in grid])*s;d=r-ss;t=np.sqrt(1+2*d@u+(d*d).sum(axis=1));exact=np.mean(field.ravel()*(1/(q*t**3)-1j/t**2)*np.exp(1j*q*t))
    assert abs(pred-exact)<=err*np.mean(abs(field))+1e-7
    return visits,approx


def material(rng,n):
    diag=rng.integers(0,10,n).astype(object);u=rng.integers(0,3,(n,2)).astype(object);v=rng.integers(0,3,(n,2)).astype(object);a=np.diag(diag)+u@v.T;corr={}
    for _ in range(5):
        i,j=map(int,rng.integers(0,n,2));corr[i,j]=int(rng.integers(-int(a[i,j]),4))
    for (i,j),d in corr.items():a[i,j]+=d
    den=max(1,max(a.sum(axis=0)));return a,(diag,u,v,corr,den)


def pull(w,m):
    diag,u,v,corr,den=m; out=w*diag+(w@u)@v.T
    for (i,j),d in corr.items():out[j]+=w[i]*d
    assert min(out)>=0;return out


def main():
    rng=np.random.default_rng(369);obs=0;code=0
    for _ in range(400):
        n=int(rng.integers(3,24));chain=[material(rng,n) for i in range(3)];x=rng.integers(0,30,n).astype(object);w=rng.integers(0,12,(3,n)).astype(object);y=x.copy();den=1
        for a,m in chain:y=a@y;den*=m[-1]
        rows=w.copy()
        for a,m in reversed(chain):rows=np.array([pull(r,m) for r in rows],dtype=object)
        assert np.array_equal(rows@x,w@y);obs+=3
    for _ in range(10000):
        den=int(rng.integers(1,10000));lo,hi=sorted(map(int,rng.integers(0,den*2+1,2)));q=lambda x:min(x,den)*255//den
        if q(lo)==q(hi):assert q(lo)==q(int(rng.integers(lo,hi+1)))
        code+=1
    # Exact metamer witness with three channels, four physical bins.
    W=sp.Matrix([[1,0,0,1],[0,1,0,1],[0,0,1,1]]);x=sp.Matrix([1,1,1,0]);y=sp.Matrix([0,0,0,1]);M=sp.diag(1,0,0,0)
    assert W*x==W*y and W*M*x!=W*M*y
    # Fit response coefficients on procedural anchors, with held-out latent interpolation.
    # The procedure really is an affine mixture of known passive material responses.
    n=27;D=np.diag(np.linspace(.1,.7,n));U=np.outer(np.linspace(0,.02,n),np.linspace(.1,.8,n));A=D;B=D*.5+U
    assert np.max(A.sum(axis=0))<=1 and np.max(B.sum(axis=0))<=1
    zs=np.linspace(0,1,9);targets=np.stack([((1-z)*A+z*B).ravel() for z in zs]);coef=np.linalg.lstsq(np.stack([1-zs,zs],axis=1),targets,rcond=None)[0]
    fit=0;maxerr=0.
    for z in rng.uniform(0,1,100):
        K=((1-z)*coef[0]+z*coef[1]).reshape(n,n);true=(1-z)*A+z*B;err=np.max(abs(K-true));maxerr=max(maxerr,err);assert err<1e-12
        for _ in range(3):
            s=rng.random(n);assert max(abs(K@s-true@s))<1e-12;fit+=1
    # A nonlinear held-out procedure is not certified by fitting endpoints.
    z=.5;bad=(1-z*z)*A+z*z*B;candidate=((1-z)*coef[0]+z*coef[1]).reshape(n,n)
    assert np.max(abs(bad-candidate))>.01
    chirps=0;visits=[];fallback=0
    for wl in [400e-9,550e-9,700e-9]:
        for _ in range(12):
            n=27;field=np.ones((n,n),complex) if _%2 else rng.normal(size=(n,n))+1j*rng.normal(size=(n,n));uv=rng.uniform(-1,1,2)
            for edit in [False,True]:
                if edit:field[2,1]+=1-.7j
                v,a=chirp_chart(field,uv,wl);visits.append(v);fallback+=a;chirps+=1
    # Explicit small-curvature case exercises the original character fallback.
    field=rng.normal(size=(27,27))+1j*rng.normal(size=(27,27));f=[123.,-81.];q=[.00001,-.00002,.00003];allow=.0001
    m,v,a=fold(field,f,q,allow,10000);grid=(2*np.arange(27)+1)/27-1;xy=np.array([(x,y) for y in grid for x in grid]);x,y=xy.T
    exact=np.mean(field.ravel()*np.exp(1j*(xy@f+q[0]*x*x+q[1]*x*y+q[2]*y*y))*np.array([np.ones(len(x)),x,y]),axis=1)
    assert a>0 and max(abs(m-exact))<=allow*np.mean(abs(field));fallback+=a
    try:chirp_chart(np.ones((27,27)),np.zeros(2),400e-9,1)
    except ValueError:pass
    else:raise AssertionError('budget refused')
    # Gram factorization, detector power before intensity-only conversion.
    gram=0
    for _ in range(100):
        a=rng.normal(size=15)+1j*rng.normal(size=15);B=rng.normal(size=(5,15))+1j*rng.normal(size=(5,15));w=rng.random(5);G=B.conj().T@np.diag(w)@B
        assert abs(a.conj()@G@a-np.dot(w,abs(B@a)**2))<1e-9;gram+=1
    print('reverse detector channels',obs,'quantizer intervals',code,'held-out affine material observations',fit,'maximum coefficient error',maxerr)
    print('chirp physical observations',chirps,'visits min/max',min(visits),max(visits),'small-curvature folds',fallback,'budget refusal passed; Gram checks',gram)
    print('metamer and nonlinear held-out counterexamples passed')
if __name__=='__main__': main()


def exact_weight_fit():
    rng=np.random.default_rng(700);fits=0;observations=0
    for _ in range(1500):
        n=int(rng.integers(1,30));den=int(rng.integers(1,150));a=rng.integers(0,101,n).tolist();b=rng.integers(0,101,n).tolist();y=rng.integers(0,101,n).tolist()
        d=[j-i for i,j in zip(a,b)];z=[j-i for i,j in zip(a,y)];dot=sum(i*j for i,j in zip(d,z));norm=sum(i*i for i in d)
        if norm==0 or dot<=0:t=0
        elif dot>=norm:t=den
        else:
            q,r=divmod(dot*den,norm);t=q+int(r>norm-r)
        loss=lambda t:sum((t*i-den*j)**2 for i,j in zip(d,z))
        assert t==min(range(den+1),key=loss);fits+=1
    for _ in range(300):
        n=9;A,am=material(rng,n);B,bm=material(rng,n);W=rng.integers(0,10,(3,n)).astype(object);x=rng.integers(0,20,n).astype(object)
        # Same common denominator after scaling the anchors.
        A=A*bm[-1];B=B*am[-1];t=int(rng.integers(0,101));M=(100-t)*A+t*B
        assert np.array_equal(W@(M@x),(W@M)@x);assert min(M.ravel())>=0 and max(M.sum(axis=0))<=100*am[-1]*bm[-1];observations+=3
    # Repeated amplitude contributions are grouped BEFORE detector power.
    for _ in range(200):
        n=9;W=rng.integers(0,10,(3,n)).astype(object);diff=rng.integers(0,20,n).astype(object);weights=rng.integers(0,10,5).tolist();contrib=[]
        for _ in range(40):
            j,m=map(int,[rng.integers(0,n),rng.integers(0,5)]);re,im=map(int,rng.integers(-10,11,2));contrib.append((j,m,re,im))
        from collections import defaultdict
        sums=defaultdict(lambda:[0,0])
        for j,m,re,im in contrib:sums[j,m][0]+=re;sums[j,m][1]+=im
        out=W@diff
        for (j,m),(re,im) in sums.items():out+=W[:,j]*weights[m]*(re*re+im*im)
        expected=diff.copy()
        for j,m,re,im in contrib:
            for j2,m2,re2,im2 in contrib:
                if j==j2 and m==m2:expected[j]+=weights[m]*(re*re2+im*im2)
        assert np.array_equal(out,W@expected);observations+=3
    print('exact grid fit global minima',fits,'convex/mixed detector checks',observations)

if __name__=='__main__':exact_weight_fit()


def regional_power_checks():
    rng=np.random.default_rng(3699);checks=0
    for _ in range(500):
        estimate=rng.normal(size=(9,4,5))+1j*rng.normal(size=(9,4,5));err=rng.uniform(0,.2,estimate.shape);phase=rng.uniform(-pi,pi,estimate.shape);truth=estimate+err*rng.random(estimate.shape)*np.exp(1j*phase)
        w=rng.random((3,9));m=rng.random(4);diff=rng.random(9);rad=err.sum(axis=-1);amp=abs(estimate.sum(axis=-1));lo=np.maximum(0,amp-rad)**2;hi=(amp+rad)**2
        low=w@(lo@m+diff);high=w@(hi@m+diff);actual=w@(abs(truth.sum(axis=-1))**2@m+diff)
        assert np.all(low<=actual+1e-12) and np.all(actual<=high+1e-12);checks+=3
    print('regional coherent/diffuse detector enclosures',checks)

if __name__=='__main__':regional_power_checks()
