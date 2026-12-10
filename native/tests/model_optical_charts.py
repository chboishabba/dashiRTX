from fractions import Fraction as Q
from random import Random
from itertools import product
r=Random(369)
# Surface = (id, axis, lo, hi, kind). Exact independent physical point-bounce oracle.
def hit(o,d,s):
    _,a,l,h,_=s
    if d[a]==0:return None
    t=Q(l[a]-o[a],d[a])
    if t<=0:return None
    if all(l[i]<=o[i]+t*d[i]<=h[i] for i in range(3)):return t

def trace(scene,o,d,depth=2):
    word=[]
    for _ in range(depth+1):
        hs=[(t,s[0],s) for s in scene if (t:=hit(o,d,s)) is not None]
        if not hs:return None
        t,_,s=min(hs);o=tuple(o[i]+t*d[i] for i in range(3))
        if s[4]=='e':return (tuple(word),s[0],o)
        if s[4]!='m':return None
        word.append(s[0]);d=tuple(-x if i==s[1] else x for i,x in enumerate(d))
    return None

def chart(scene,word,emit,domain):
    by={s[0]:s for s in scene};sign=[1]*3;off=[0]*3;legs=[]
    def transform(s):
        id,a,l,h,k=s;x=[sign[i]*l[i]+off[i] for i in range(3)];y=[sign[i]*h[i]+off[i] for i in range(3)]
        return (id,a,tuple(map(min,zip(x,y))),tuple(map(max,zip(x,y))),k)
    for id in word+(emit,):
        s=by[id];target=transform(s);legs.append((target,[transform(t) for t in scene if t[0]!=id]))
        if id!=emit:
            a=s[1];off[a]+=sign[a]*2*s[2][a];sign[a]*=-1
    end=legs[-1][0];lo=tuple(min(a,b) for a,b in zip(domain[0],end[2]));hi=tuple(max(a,b) for a,b in zip(domain[1],end[3]))
    legs=[(s,[p for p in ps if all(p[2][i]<=hi[i] and p[3][i]>=lo[i] for i in range(3))]) for s,ps in legs]
    return legs,sign,off

def query(c,o,d):
    legs,sign,off=c;end=hit(o,d,legs[-1][0]);work=1
    if end is None:return None,work
    prev=Q(0)
    for k,(s,ps) in enumerate(legs):
        t=end if k==len(legs)-1 else hit(o,d,s)
        work+=int(k!=len(legs)-1)
        if t is None or t<=prev or t>end or (k<len(legs)-1 and t==end):return None,work
        for p in ps:
            work+=1;u=hit(o,d,p)
            if u is not None and u>prev and (u<t or (u==t and p[0]<s[0])):return None,work
        prev=t
    return (tuple(s[0] for s,_ in legs[:-1]),legs[-1][0][0],tuple(sign[i]*(o[i]+end*d[i]-off[i]) for i in range(3))),work

base=[(1,1,(-10,4,0),(10,4,20),'m'),(2,0,(4,-10,0),(4,10,20),'m'),(3,2,(1,-1,10),(3,1,10),'e')]
base += [(i,2,(100,100,20),(110,110,20),'o') for i in range(10,50)]
domain=((-1,-1,-1),(1,1,1));counts=[0,0,0];words=[(1,2),(2,1)]
for scene in [base,base+[(0,2,(2,3,5),(4,5,5),'o')],base+[(0,0,(2,-1,2),(2,4,10),'o')]]:
    for word in words:
        c=chart(scene,word,3,domain)
        for ox,oy in product(range(-1,2),repeat=2):
            for dx,dy in product(range(-12,13),repeat=2):
                o=(ox,oy,0);d=(dx,dy,10);a,w=query(c,o,d);b=trace(scene,o,d)
                expected=b if b is not None and b[:2]==(word,3) else None
                assert a==expected,(a,expected,o,d,word)
                counts[0]+=1;counts[1]+=a is not None;counts[2]+=w
assert query(chart(base,(1,2),3,domain),(0,0,0),(6,8,10))[0] is not None
print('optical chart queries, hits, charged aperture+candidate tests:',counts)
# Exact rational alpha-compositing against direct front-to-back accumulation.
def layer(a,c):return (a*c,255-a,255)
def join(a,b):return (a[0]*b[2]+a[1]*b[0],a[1]*b[1],a[2]*b[2])
for _ in range(10000):
    n=r.randrange(1,16);ls=[(r.randrange(256),r.randrange(256)) for _ in range(n)]
    bg=r.randrange(256);p=(0,1,1);v=Q(0);t=Q(1)
    for a,c in ls:p=join(p,layer(a,c));v+=t*Q(a,255)*c;t*=Q(255-a,255)
    assert Q(p[0]+p[1]*bg,p[2])==v+t*bg
    k=r.randrange(n+1);prefix=(0,1,1)
    for a,c in ls[:k]:prefix=join(prefix,layer(a,c))
    assert 0<=((p[0]+p[1]*bg)//p[2])-prefix[0]//prefix[2]<=(255*prefix[1]+prefix[2]-1)//prefix[2]
print('ordered compositing and tail controls: 10000')
# PRT/PTT scalar monomial quotient, dynamic source and material.
from collections import defaultdict
for _ in range(2000):
    e=[r.randrange(20) for _ in range(4)];m=[r.randrange(10) for _ in range(3)]
    terms=[(r.randrange(4),tuple(r.randrange(3) for _ in range(r.randrange(5))),r.randrange(20)) for _ in range(30)]
    groups=defaultdict(int)
    from math import prod
    for i,f,w in terms:groups[i,tuple(sorted(f))]+=w
    assert sum(w*e[i]*prod(m[j] for j in f) for i,f,w in terms)==sum(w*e[i]*prod(m[j] for j in f) for (i,f),w in groups.items())
print('scalar transfer quotient controls: 2000')
# Three-valued affine classifier: each inequality is bounded separately.
def classify(c,origin,rect,f):
    x0,x1,y0,y1=rect
    ds=list(product((x0,x1),(y0,y1),(f,)))
    def lin(v,strict):
        signs=[sum(a*b for a,b in zip(v,d))>(0 if strict else -1) for d in ds]
        return 2 if all(signs) else 0 if not any(signs) else 1
    def event(s):
        _,a,l,h,_=s;delta=l[a]-origin[a];n=abs(delta);den=[0]*3;den[a]=(delta>0)-(delta<0)
        if delta==0:return n,den,0
        b=lin(den,True)
        for i in range(3):
            u=[(origin[i]-l[i])*z for z in den];u[i]+=n
            v=[(h[i]-origin[i])*z for z in den];v[i]-=n
            b=min(b,lin(u,False),lin(v,False))
        return n,den,b
    def before(a,b,strict=True):return lin([b[0]*u-a[0]*v for u,v in zip(a[1],b[1])],strict)
    legs,_,_=c;end=event(legs[-1][0]);status=end[2];prev=None
    for k,(s,ps) in enumerate(legs):
        e=event(s);status=min(status,e[2])
        if prev is not None:status=min(status,before(prev,e))
        if k+1<len(legs):status=min(status,before(e,end))
        for p in ps:
            b=event(p);blocks=b[2]
            if prev is not None:blocks=min(blocks,before(prev,b))
            blocks=min(blocks,before(b,e,p[0]>=s[0]));status=min(status,2-blocks)
        prev=e
    return status
counts=[0,0,0];pixels=0
for scene in [base,base+[(0,2,(2,3,5),(4,5,5),'o')]]:
    for word in words:
        c=chart(scene,word,3,domain)
        for _ in range(1200):
            x,y=r.randrange(-15,15),r.randrange(-15,15);sx,sy=r.randrange(5),r.randrange(5)
            o=(r.randrange(-1,2),r.randrange(-1,2),0);rect=(x,x+sx,y,y+sy)
            a=classify(c,o,rect,10);counts[a]+=1
            if a!=1:
                for dx,dy in product(range(x,x+sx+1),range(y,y+sy+1)):
                    assert (query(c,o,(dx,dy,10))[0] is not None)==(a==2);pixels+=1
print('affine tile classifications rejected/mixed/visible:',counts,'decided pixels:',pixels)
c=chart(base,(1,2),3,domain);visible=0;pixels=0
for x,y in product(range(550,651,10),range(750,851,10)):
    rect=(x,x+5,y,y+5);a=classify(c,(0,0,0),rect,1000)
    if a==2:
        visible+=1
        for dx,dy in product(range(x,x+6),range(y,y+6)):
            assert trace(base,(0,0,0),(dx,dy,1000))==query(c,(0,0,0),(dx,dy,1000))[0];pixels+=1
assert visible>0
print('targeted visible tiles:',visible,'independent physical pixel equalities:',pixels)
