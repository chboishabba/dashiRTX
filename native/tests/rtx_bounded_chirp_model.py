"""Independent Q40 directional geometry and original selected-stage model."""
from rtx_bounded_fourier_model import S, ZERO, ONE, add, neg, mul, div, cadd, cmul, root, selected, inside
from math import isqrt
from fractions import Fraction as F
from random import Random
import mpmath as mp

def exact(x): return (x,x)
def ratio(n,d): return (n*S//d,-(-n*S//d))
def sub(a,b): return add(a,neg(b))
def times(a,n): return tuple(sorted(x*n for x in a))
def quot(a,b):
    assert b[0]>0
    vals=[F(x*S,y) for x in a for y in b]
    return (min(vals).__floor__(),max(vals).__ceil__())
def sq(a):
    l=0 if a[0]<=0<=a[1] else min(map(abs,a));h=max(map(abs,a))
    return l*l//S,-(-h*h//S)
def sqrt(a):
    assert a[0]>=0
    l=isqrt(a[0]*S);h=isqrt(a[1]*S)
    return l,h+(h*h!=a[1]*S)
def up(a): return exact(a[1])
def norm(a): return exact(sum(max(map(abs,b)) for b in a))
def real(a): return a,(0,0)
def dot(a,b): return add(mul(a[0],b[0]),mul(a[1],b[1]))
def phase(a):
    if a[1]-a[0]>=S:return ((-S,S),(-S,S))
    r=root(a[0],S);e=mul(exact(6908435304716),exact(a[1]-a[0]))[1]
    return tuple((max(-S,l-e),min(S,h+e)) for l,h in r)
def quad(q,x,y):return add(add(mul(q[0],sq(x)),mul(q[1],mul(x,y))),mul(q[2],sq(y)))
def chart(h,offset,gap,cycles_per):
    one=exact(S);r=sqrt(add(add(sq(offset[0]),sq(offset[1])),sq(gap)))
    u=[quot(x,r) for x in offset];s=[quot(h,r)]*2
    a=sqrt(add(sq(times(s[0],2)),sq(times(s[1],2))))
    assert a[1]<S//2
    b=sub(one,a);b2=sq(b);b4=sq(b2);b5=mul(b4,b);a2=sq(a)
    cycles=mul(r,cycles_per);q=mul(cycles,(6908435304714,6908435304716));inv=quot(one,q)
    amp=add(add(quot(times(a2,3),b4),quot(a2,b)),mul(add(quot(times(a2,6),b5),quot(div(times(a2,3),2),b)),inv))
    coeff=add(add(one,inv),mul(add(exact(2*S),times(inv,3)),a))
    pe=exact(min(2*S,div(quot(mul(q,mul(a2,a)),b),2)[1]))
    err=up(add(amp,mul(coeff,pe)))
    scale=quot(mul(gap,cycles_per),sq(r))
    sx,sy=s;ux,uy=u
    quadc=[div(mul(mul(cycles,sq(sx)),sub(one,sq(ux))),2),neg(mul(mul(cycles,mul(sx,sy)),mul(ux,uy))),div(mul(mul(cycles,sq(sy)),sub(one,sq(uy))),2)]
    lin=[neg(mul(cycles,mul(sx,ux))),neg(mul(cycles,mul(sy,uy)))]
    return s,u,cycles,inv,scale,quadc,lin,err

def query(c,uv):
    s,u,cycles,inv,scale,q,lin,err=c
    r=[mul(x,y) for x,y in zip(s,uv)];l=dot(u,r);v=[sub(x,mul(y,l)) for x,y in zip(r,u)]
    f=[sub(x,mul(cycles,mul(y,z))) for x,y,z in zip(lin,s,v)]
    a=(inv,exact(-S));b=(times(inv,-3),exact(2*S))
    co=[cadd(a,cmul(b,real(l))),*[cmul(b,real(neg(mul(x,y)))) for x,y in zip(u,s)]]
    p=add(add(cycles,mul(cycles,l)),div(mul(cycles,sub(add(sq(r[0]),sq(r[1])),sq(l))),2))
    return f,q,co,phase(p),scale,err

def coord(i,n):return ratio(2*i+1-n,n)
def prep(field,n,base,q):
    result=[[],[],[]];mass=(0,0)
    for j,a in enumerate(field):
        x,y=coord(j%n,n),coord(j//n,n);p=cmul(a,phase(add(dot(base,[x,y]),quad(q,x,y))))
        mass=add(mass,norm(a))
        for r,b in zip(result,[exact(S),x,y]):r.append(cmul(p,real(b)))
    return result,up(div(mass,n*n))
def complete(q,m,mass,weight,defect):
    f,Q,co,carrier,scale,err=q;value=ZERO;amp=(0,0)
    for a,b in zip(co,m):value=cadd(value,cmul(a,b));amp=add(amp,norm(a))
    e=mul(mul(mul(add(err,mul(amp,defect)),mass),weight),scale)[1]
    out=cmul(cmul(value,carrier),real(mul(weight,scale)))
    return tuple((l-e,h+e) for l,h in out)
def observe(q,base,moments,mass,n,weight,aligned):
    delta=[sub(x,y) for x,y in zip(q[0],base)]
    if aligned:
        # center-bin query; interval dependency loses correlation but remains sound
        assert all(max(map(abs,x))<S//1000 for x in delta)
        m=[]
        for data in moments:
            rows=[selected(data[y*n:(y+1)*n],[3],[0])[0][0] for y in range(n)]
            v=selected(rows,[3],[0])[0][0];m.append(tuple(div(a,n*n) for a in v))
        defect=up(mul(exact(sum(max(map(abs,x)) for x in delta)),exact(6908435304716)))
    else:
        m=[ZERO]*3
        for j in range(n*n):
            p=phase(dot(delta,[coord(j%n,n),coord(j//n,n)]))
            m=[cadd(v,cmul(data[j],p)) for v,data in zip(m,moments)]
        m=[tuple(div(a,n*n) for a in v) for v in m];defect=(0,0)
    return complete(q,m,mass,weight,defect)
def main():
    mp.mp.dps=80;rng=Random(369);count=0;maxerr=0
    for wl in [400,550,700]:
        for hden in [1000,2000]:
            h=ratio(1,hden);cp=ratio(10**9,wl)
            c=chart(h,[exact(10*S),(0,0)],exact(10*S),cp)
            print('wavelength',wl,'halfwidth',1/hden,'bounded kernel error',float(F(c[-1][1],S)))
            maxerr=max(maxerr,c[-1][1]/S)
            for k in range(8):
                n=3;field=[real(ratio(rng.randrange(-10,11),10)) for j in range(n*n)]
                # use exact dyadic source values in reference to avoid choosing a rounded endpoint
                field=[real(exact(a[0][0])) for a in field]
                q0=query(c,[(0,0)]*2);moments,mass=prep(field,n,q0[0],q0[1]);weight=times(sq(h),4)
                for uv,aligned in [([0,0],True),([rng.randrange(-10,11),rng.randrange(-10,11)],False)]:
                    q=query(c,[ratio(x,10) for x in uv]);v=observe(q,q0[0],moments,mass,n,weight,aligned)
                    hh=mp.mpf(1)/hden;freq=mp.mpf(10**9)/wl;kk=2*mp.pi*freq;truth=0j
                    for j,aa in enumerate(field):
                        x=(mp.mpf(2*(j%n)+1)/n-1);y=(mp.mpf(2*(j//n)+1)/n-1)
                        dx=10+hh*(mp.mpf(uv[0])/10-x);dy=hh*(mp.mpf(uv[1])/10-y);r=mp.sqrt(dx*dx+dy*dy+100)
                        truth+=mp.mpf(aa[0][0])/S*(1-1j*kk*r)*mp.exp(1j*kk*r)*10/(2*mp.pi*r**3)*4*hh**2/n**2
                    assert inside(v,truth),(wl,hden,uv,v,truth)
                    count+=1
    print('bounded physical directional observations:',count,'max geometry bound:',maxerr)
if __name__=='__main__':main()
