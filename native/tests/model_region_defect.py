from fractions import Fraction as F
from random import Random
from itertools import product
r=Random(369)
Q=1<<40

def projected(R,S,z,b):
    t,B=b
    lo=[(z-t)*R[0][i]+t*S[0][i] for i in range(2)]
    hi=[(z-t)*R[1][i]+t*S[1][i] for i in range(2)]
    if any(hi[i]<z*B[0][i] or lo[i]>z*B[1][i] for i in range(2)):return 1
    if all(lo[i]>=z*B[0][i] and hi[i]<=z*B[1][i] for i in range(2)):return 0
    return 2

def bound(R,S,z,bs):
    vis=[projected(R,S,z,b) for b in bs]
    if 0 in vis:return (0,0)
    near=far=z*z
    for i in range(2):
        a=S[0][i]-R[1][i];b=S[1][i]-R[0][i]
        near+=(0 if a<=0<=b else min(abs(a),abs(b)))**2
        far+=max(abs(a),abs(b))**2
    area=(S[1][0]-S[0][0])*(S[1][1]-S[0][1]);num=area*z*z*Q
    return (0 if 2 in vis else num//(far*far),-(-num//(near*near)))

def rect():
    x,y=[r.randint(-12,12) for _ in range(2)]
    return ((x,y),(x+r.randint(1,8),y+r.randint(1,8)))
def sample(R):return tuple(F(a)+(b-a)*F(r.randrange(17),16) for a,b in zip(*R))
def blocked(x,y,z,b):
    t,B=b;p=[x[i]+F(t,z)*(y[i]-x[i]) for i in range(2)]
    return all(B[0][i]<=p[i]<=B[1][i] for i in range(2))
counts=[0,0,0];checks=0
for _ in range(1800):
    R,S=rect(),rect();z=r.randint(2,30);bs=[(r.randrange(1,z),rect()) for _ in range(r.randrange(5))]
    lo,hi=bound(R,S,z,bs);area=(S[1][0]-S[0][0])*(S[1][1]-S[0][1])
    for b in bs:counts[projected(R,S,z,b)]+=1
    for _ in range(16):
        x,y=sample(R),sample(S);d=z*z+sum((a-b)**2 for a,b in zip(x,y))
        v=0 if any(blocked(x,y,z,b) for b in bs) else F(Q*area*z*z,d*d)
        assert lo<=v<=hi;checks+=1
print('exact regional sample enclosures',checks,'blocked/clear/mixed single-blocker cases',counts)
# Independent full integer-complex propagation vs sparse signed edge changes.
def full(layers,src):
    states=[src[:]]
    for edges in layers:
        out=[0j]*len(src)
        for u,v,w in edges:out[v]+=w*states[-1][u]
        states.append(out)
    return states
visits=dense=0
for _ in range(1200):
    n=12;depth=5
    layers=[[(r.randrange(n),r.randrange(n),complex(r.randrange(-2,3),r.randrange(-2,3))) for _ in range(28)] for _ in range(depth)]
    src=[complex(r.randrange(-2,3),r.randrange(-2,3)) for _ in range(n)];old=full(layers,src)
    new=[row[:] for row in layers];newsrc=src[:];j=r.randrange(n);newsrc[j]+=1j
    l,e=r.randrange(depth),r.randrange(28);u,v,w=new[l][e];new[l][e]=(u,v,w+1)
    changed={j:newsrc[j]};replay=[newsrc[:]]
    for i,row in enumerate(layers):
        touched={k for k,(u,v,w) in enumerate(row) if u in changed}
        if i==l:touched.add(e)
        out=old[i+1][:]
        for k in touched:
            u,v,w=row[k];nw=new[i][k][2]
            out[v]+=nw*changed.get(u,old[i][u])-w*old[i][u]
        changed={j:x for j,x in enumerate(out) if x!=old[i+1][j]};replay.append(out)
        visits+=len(touched);dense+=len(row)
    assert replay==full(new,newsrc)
print('signed edits',1200,'edge visits',visits,'dense',dense)
