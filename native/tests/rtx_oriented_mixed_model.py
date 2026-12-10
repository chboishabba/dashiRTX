"""Independent finite Q40/rational oriented geometry and mixed energy checks.
Not a native i128 or continuum execution. Pi reference is a rational in the
Machin enclosure; exact sampled geometry uses rational unit normals.
"""
from fractions import Fraction as F
from math import floor, ceil, isqrt
from random import Random
from itertools import product
from decimal import Decimal, localcontext
S=1<<40
r=Random(369)
PI=(3454217652357,3454217652358)
PI_REF=F(sum(PI),2*S)
Z=(0,0); O=(S,S)
def box(x):return floor(F(x)*S),ceil(F(x)*S)
def add(a,b):return a[0]+b[0],a[1]+b[1]
def sub(a,b):return a[0]-b[1],a[1]-b[0]
def mul(a,b):
    p=[x*y for x in a for y in b];return min(p)//S,-(-max(p)//S)
def div(a,b):
    assert b[0]>0;p=[F(x*S,y) for x in a for y in b];return floor(min(p)),ceil(max(p))
def sq(a):
    l=0 if a[0]<=0<=a[1] else min(map(abs,a));h=max(map(abs,a));return l*l//S,-(-h*h//S)
def sqrt(a):
    assert a[0]>=0;l=isqrt(a[0]*S);h=isqrt(a[1]*S);return l,h+int(h*h!=a[1]*S)
def clip(a,l=0,h=S):
    z=max(l,a[0]),min(h,a[1]);assert z[0]<=z[1];return z
def contains(a,x):return F(a[0],S)<=x<=F(a[1],S)
def sum_i(a):
    z=Z
    for x in a:z=add(z,x)
    return z
def dot(a,b):return sum_i(mul(x,y) for x,y in zip(a,b))
def cross(a,b):return tuple(sub(mul(a[(i+1)%3],b[(i+2)%3]),mul(a[(i+2)%3],b[(i+1)%3])) for i in range(3))
def addv(a,b):return tuple(add(x,y) for x,y in zip(a,b))
def subv(a,b):return tuple(sub(x,y) for x,y in zip(a,b))
def scale(a,b):return tuple(mul(x,b) for x in a)
def length(a):return sqrt(sum_i(sq(x) for x in a))
def normal(v):
    m=max(map(abs,v));a=tuple(box(F(x,m)) for x in v);n=length(a);return tuple(clip(div(x,n),-S,S) for x in a)
def raw_cross(a,b):return tuple(a[(i+1)%3]*b[(i+2)%3]-a[(i+2)%3]*b[(i+1)%3] for i in range(3))
def raw_dot(a,b):return sum(x*y for x,y in zip(a,b))
def xyz(a):return tuple(box(x) for x in a)
def raw_unit(v):
    n=isqrt(raw_dot(v,v));assert n*n==raw_dot(v,v);return tuple(F(x,n) for x in v)
class Patch:
    def __init__(self,o,u,v):
        self.o,self.u,self.v=o,u,v;assert raw_dot(u,v)==0
        self.raw=raw_cross(u,v);self.n=normal(self.raw);self.exact_n=raw_unit(self.raw)
        self.area=mul(length(xyz(u)),length(xyz(v)));self.exact_area=isqrt(raw_dot(self.raw,self.raw))
    def bounds(self,uv):return addv(xyz(self.o),addv(scale(xyz(self.u),uv[0]),scale(xyz(self.v),uv[1])))
    def point(self,uv):return tuple(F(x)+a*uv[0]+b*uv[1] for x,a,b in zip(self.o,self.u,self.v))
def visibility(a,b,block):
    axis,lo,hi=block
    if any(max(x[1],y[1])<l*S or min(x[0],y[0])>h*S for x,y,l,h in zip(a,b,lo,hi)):return 1
    q=lo[axis]*S;z=(q,q);rr=a[axis];ss=b[axis]
    if rr[1]<q<ss[0]:t=div(sub(z,rr),sub(ss,rr))
    elif ss[1]<q<rr[0]:t=div(sub(rr,z),sub(rr,ss))
    else:return 0
    p=addv(a,scale(subv(b,a),clip(t)));inside=True
    for i in range(3):
        if i==axis:continue
        if p[i][1]<lo[i]*S or p[i][0]>hi[i]*S:return 1
        inside &= p[i][0]>=lo[i]*S and p[i][1]<=hi[i]*S
    return -1 if inside else 0
def exact_visible(a,b,block):
    i,l,h=block;d=b[i]-a[i]
    if d==0:return True # mixed coplanar legs are unresolved by the producer
    t=F(l[i]-a[i],d)
    return not (0<t<1 and all(l[j]<=a[j]+t*(b[j]-a[j])<=h[j] for j in range(3) if j!=i))
def cell(a,b,ru,su,blocks):
    x=a.bounds(ru);y=b.bounds(su);d=subv(y,x);nr=dot(a.n,d);ns=dot(b.n,scale(d,(-S,-S)))
    if nr[1]<=0 or ns[1]<=0:return Z
    vis=[visibility(x,y,v) for v in blocks]
    if -1 in vis:return Z
    rr=sum_i(sq(v) for v in d)
    if rr[0]<=0:return (0,S)
    norm=sqrt(rr)
    cosine=lambda v:clip(div((max(0,v[0]),max(0,v[1])),norm))
    area=mul(mul(b.area,(su[0][1]-su[0][0],)*2),(su[1][1]-su[1][0],)*2)
    z=clip(div(mul(mul(div(area,rr),cosine(nr)),cosine(ns)),PI))
    return (0,z[1]) if 0 in vis else z

def samples(uv):
    return product(*[(F(l,S),F(l+h,2*S),F(h,S)) for l,h in uv])
counts=dict(oriented_samples=0,visibility_checks=0,partition_checks=0,frame_checks=0,mixed_energy_checks=0)
# Rational rotations preserve orthogonal edge charts and exact lengths.
rotations=[((1,0,0),(0,1,0),(0,0,1)),((3,0,4),(0,5,0),(-4,0,3)),((4,0,-3),(0,5,0),(3,0,4))]
for case in range(180):
    # Two nonparallel facing patches. Vary source location/edge length.
    a=Patch((0,0,0),(4,0,0),(0,4,0))
    o=(r.randrange(8,15),r.randrange(-3,3),r.randrange(2,7))
    if case%3==0:b=Patch(o,(0,0,3),(0,4,0))
    elif case%3==1:b=Patch(o,(3,0,4),(0,-5,0))
    else:b=Patch(o,(-3,0,4),(0,5,0))
    blocks=[]
    if case%3==0:blocks=[(0,(6,-3,-2),(6,r.randrange(0,9),10))]
    ru=((0,S),(0,S)) if case%2==0 else ((S//2,S//2),(S//2,S//2))
    root=cell(a,b,ru,((0,S),(0,S)),blocks)
    # Four child source boxes, complete disjoint interiors.
    children=list(product([(0,S//2),(S//2,S)],repeat=2));child=[cell(a,b,ru,c,blocks) for c in children]
    total=sum_i(child);best=clip((max(root[0],total[0]),min(root[1],total[1])))
    for u in samples(ru):
        x=a.point(u);total_truth=F(0)
        for su,z in zip(children,child):
            area=F(b.exact_area,4);vals=[]
            for v in samples(su):
                y=b.point(v);d=tuple(y[i]-x[i] for i in range(3));rr=raw_dot(d,d)
                for block in blocks:
                    status=visibility(a.bounds(ru),b.bounds(su),block);actual=exact_visible(x,y,block)
                    assert status==0 or (status==1)==actual;counts['visibility_checks']+=1
                visible=all(exact_visible(x,y,bk) for bk in blocks)
                f=area*max(F(0),raw_dot(a.exact_n,d))*max(F(0),-raw_dot(b.exact_n,d))/(PI_REF*rr**2) if visible else F(0)
                assert contains(z,f);vals.append(f);counts['oriented_samples']+=1
            total_truth+=sum(vals)/len(vals)
        assert contains(best,total_truth);counts['partition_checks']+=1
# Independent exact reflected directions and high-precision Snell reference.
for case in range(300):
    p=Patch((0,0,0),(3,0,4),(0,5,0)) if case%2 else Patch((0,0,0),(5,0,0),(0,5,0))
    # Integer 3-4-5 direction in local chart, transformed exactly.
    u=raw_unit(p.u);n=p.exact_n;tangent,ci=r.choice([(F(3,5),F(4,5)),(F(4,5),F(3,5)),(F(0),F(1))])
    de=tuple(tangent*u[i]-ci*n[i] for i in range(3));dr=tuple(int(x*25) for x in de)
    d=normal(dr);nn=p.n;cos=clip(sub(Z,dot(d,nn))) if tangent else O
    assert contains(cos,ci)
    reflected=addv(d,scale(nn,mul(box(2),cos))) if tangent else scale(d,(-S,-S))
    for i in range(3):assert contains(reflected[i],de[i]+2*ci*n[i]);counts['frame_checks']+=1
    eta=r.choice([F(2,3),F(3,2),F(1)]);sin2=eta*eta*(1-ci*ci)
    s2=mul(sq(box(eta)),clip(sub(O,sq(cos))))
    assert contains(s2,sin2)
    if sin2>1:assert s2[0]>S;continue
    if s2[1]>S:continue # interval critical-angle refusal
    ct=sqrt(clip(sub(O,s2)));trans=subv(scale(addv(d,scale(nn,cos)),box(eta)),scale(nn,ct))
    with localcontext() as ctx:
        ctx.prec=60
        dec=lambda z:Decimal(z.numerator)/Decimal(z.denominator)
        t=(Decimal(1)-dec(sin2)).sqrt()
        for i in range(3):
            ref=dec(eta*tangent*u[i])-t*dec(n[i]);l,h=trans[i]
            assert Decimal(l)/S-Decimal('1e-55')<=ref<=Decimal(h)/S+Decimal('1e-55');counts['frame_checks']+=1
# Mixed terminal: exact energy numerator units, group coherent amplitudes
# before squared norm. Diffuse Q40 density * gain is regridded to Q80.
for case in range(300):
    groups={};actual={};diffuse={};truth={}
    for _ in range(20):
        key=(r.randrange(5),r.randrange(3));x,y=(r.randrange(-S,S+1) for _ in range(2));w=r.randrange(16)
        old=groups.get(key,(Z,Z));groups[key]=(add(old[0],(x-w,x+w)),add(old[1],(y-w,y+w)))
        a,b=actual.get(key,(0,0));actual[key]=(a+x,b+y)
    for i in range(5):
        v=r.randrange(S+1);g=r.randrange(S+1);q=mul((v,v),(g,g));diffuse[i]=(q[0]*S,q[1]*S);truth[i]=v*g
    for (bin,mode),(x,y) in groups.items():
        def square_raw(a):return (0 if a[0]<=0<=a[1] else min(map(abs,a))**2,max(map(abs,a))**2)
        weight=mode+1;z=add(square_raw(x),square_raw(y));diffuse[bin]=add(diffuse[bin],tuple(weight*v for v in z))
        a,b=actual[bin,mode];truth[bin]+=weight*(a*a+b*b)
    for i in range(5):assert diffuse[i][0]<=truth[i]<=diffuse[i][1];counts['mixed_energy_checks']+=1
print(counts)
