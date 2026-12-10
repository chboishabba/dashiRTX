"""Independent rational axis-rectangle ray/angle model, not native acceptance."""
from fractions import Fraction as F
from random import Random

Z=(F(0),F(0)); O=(F(1),F(1))
PI=(F(3141592653589793,10**15),F(3141592653589794,10**15))
def exact(a):return F(a),F(a)
def add(a,b):return a[0]+b[0],a[1]+b[1]
def sub(a,b):return a[0]-b[1],a[1]-b[0]
def mul(a,b):
    p=[x*y for x in a for y in b];return min(p),max(p)
def div(a,b):
    assert not b[0]<=0<=b[1]
    return mul(a,(1/b[1],1/b[0]))
def square(a):return (F(0) if a[0]<=0<=a[1] else min(x*x for x in a),max(x*x for x in a))
def total(xs):
    out=Z
    for x in xs:out=add(out,x)
    return out
# Axis plane, coordinate, closed transverse rectangle, normal sign.
def possible(r,d,p):
    axis,h,lo,hi,sign=p; a=sub(exact(h),r[axis]);b=d[axis]
    if b[0]<=0<=b[1]:
        if b==Z and not a[0]<=0<=a[1]:return 'miss'
        return 'maybe'
    t=div(a,b)
    if t[1]<=0:return 'miss'
    if t[0]<=0:return 'maybe'
    coords=[add(r[k],mul(t,d[k])) for k in range(3) if k!=axis]
    if any(c[1]<l or c[0]>h for c,l,h in zip(coords,lo,hi)):return 'miss'
    if any(c[0]<l or c[1]>h for c,l,h in zip(coords,lo,hi)):return 'maybe'
    return t, b[1]<0 if sign==1 else b[0]>0

def classify(r,d,ps):
    hits=[]
    for j,p in enumerate(ps):
        c=possible(r,d,p)
        if c=='maybe':return 'unknown'
        if c!='miss':hits.append((c[0],j if c[1] else 'absorbed'))
    if not hits:return 'escape'
    hits.sort(key=lambda h:h[0][1]);t,label=hits[0]
    return label if all(t[1]<u[0] for u,_ in hits[1:]) else 'unknown'

# Separate exact point oracle; no interval classifier is used.
def point_hit(r,d,ps):
    hits=[]
    for j,(axis,h,lo,hi,sign) in enumerate(ps):
        if d[axis]==0:continue
        t=(h-r[axis])/d[axis]
        if t<=0:continue
        q=[r[k]+t*d[k] for k in range(3) if k!=axis]
        if all(l<=v<=h for v,l,h in zip(q,lo,hi)):
            hits.append((t,j if d[axis]*sign<0 else 'absorbed'))
    if not hits:return 'escape'
    t=min(x[0] for x in hits); labels=[l for u,l in hits if u==t]
    return labels[0] if len(labels)==1 else 'tie'

def direction(face,a,b,one):
    minus=tuple(-x for x in one) if isinstance(one,tuple) else -one
    return [(a,b,one),(one,a,b),(minus,a,b),(a,one,b),(a,minus,b)][face]
def run():
    rng=Random(369); cells=checks=resolved=unknown=mass_checks=0
    for trial in range(20):
        ps=[(2,F(2),(-2,-2),(2,2),-1), (2,F(5),(-4,-4),(4,4),-1),
            (0,F(3),(-4,1),(4,6),-1),(1,F(-3),(-4,1),(4,6),1)]
        # Shift opaque near panel, including back-facing occlusion.
        off=rng.randrange(-3,4);ps[0]=(2,F(2),(off-2,-2),(off+2,2),rng.choice([-1,1]))
        r=(exact(F(rng.randrange(-2,3),4)),exact(F(rng.randrange(-2,3),4)),Z)
        masses=[]
        for face in range(5):
            for a in range(8):
                for b in range(8):
                    A=(F(-1)+F(a,4),F(-1)+F(a+1,4))
                    B=(F(-1)+F(b,4),F(-1)+F(b+1,4)) if face==0 else (F(b,8),F(b+1,8))
                    d=direction(face,A,B,O); label=classify(r,d,ps);cells+=1
                    resolved+=label!='unknown';unknown+=label=='unknown'
                    norm2=total(square(x) for x in d);jac=div(d[2],mul(PI,square(norm2)))
                    area=(A[1]-A[0])*(B[1]-B[0]);masses.append(mul(exact(area),jac))
                    for u,v in [(F(1,4),F(1,4)),(F(1,2),F(1,2)),(F(3,4),F(3,4))]:
                        x=A[0]+u*(A[1]-A[0]);y=B[0]+v*(B[1]-B[0]);ray=direction(face,x,y,F(1))
                        truth=point_hit(tuple(x[0] for x in r),ray,ps)
                        if label!='unknown':assert label==truth;checks+=1
                        # PI rational bracket gives independent point-Jacobian bracket.
                        n=sum(x*x for x in ray);j=(ray[2]/(PI[1]*n*n),ray[2]/(PI[0]*n*n))
                        assert jac[0]<=j[0]<=j[1]<=jac[1];mass_checks+=1
        lo,hi=total(masses);assert lo<=1<=hi
    # Near back-facing opaque patch hides a far radiating patch.
    ps=[(2,F(2),(-2,-2),(2,2),1),(2,F(5),(-4,-4),(4,4),-1)]
    assert classify((Z,Z,Z),(Z,Z,O),ps)=='absorbed'
    print(dict(scenes=20,cells=cells,resolved=resolved,unknown=unknown,
               resolved_ray_checks=checks,jacobian_checks=mass_checks,unit_mass_enclosures=20))
if __name__=='__main__':run()
