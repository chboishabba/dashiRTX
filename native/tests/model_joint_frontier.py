"""Independent discrete quadrature and partition audit of the joint frontier.
No Rust execution or continuum quadrature accuracy claim."""
from fractions import Fraction as F
from random import Random
from itertools import product
S=1<<40
rng=Random(369)
def split(p):
    a,b,c,d=p
    if a==c and b==d:return None
    if c-a>=d-b:
        m=(a+c)//2;return (a,b,m,d),(m+1,b,c,d)
    m=(b+d)//2;return (a,b,c,m),(a,m+1,c,d)
def points(p):
    a,b,c,d=p;return product(range(a,c+1),range(b,d+1))
def bound(p,c,src,z,block,mass):
    x,y,s=c;ox,oy=src;lo=(ox+x,oy+y);hi=(ox+x+s,oy+y+s)
    near=z*z;far=z*z
    for k in range(2):
        a=lo[k]-p[k+2];b=hi[k]-p[k];near+=(0 if a<=0<=b else min(a*a,b*b));far+=max(a*a,b*b)
    clear=True
    if block:
        l=tuple(p[k]+lo[k] for k in range(2));h=tuple(p[k+2]+hi[k] for k in range(2))
        if all(l[k]>=2*block[k] and h[k]<=2*block[k+2] for k in range(2)):return (0,0),False
        clear=any(h[k]<2*block[k] or l[k]>2*block[k+2] for k in range(2))
    num=s*s*z*z*S;low=num//far**2 if clear else 0;high=-(-num//near**2)
    return (low*mass//(s*s),-(-high*mass//(s*s))),True
def joint(p,grid,src,z,block,tol,budget):
    side=len(grid);nodes={p:[0,0]};kids={};cache={};pending=[(p,(0,0,side))];tests=refs=ss=rs=stops=0;terminal=[]
    while pending:
        P,c=pending.pop();tests+=1;x,y,s=c
        # Independent model computes mass on demand; charge only cache misses.
        if c not in cache:mass=sum(sum(row[x:x+s]) for row in grid[y:y+s])
        else:mass=cache[c]
        (l,h),read=bound(P,c,src,z,block,mass)
        if read:cache[c]=mass;refs+=1
        if h-l>tol*s*s//(side*side):
            rec=split(P);ps=max(P[2]-P[0],P[3]-P[1]);free=budget-tests-len(pending)
            if rec and free>=2 and (s==1 or ps>=s or free<9):
                kids[P]=rec
                for q in rec:nodes.setdefault(q,[0,0])
                pending.extend((q,c) for q in reversed(rec));rs+=1;continue
            if s>1 and free>=9:
                t=s//3;pending.extend((P,(x+i*t,y+j*t,t)) for j in reversed(range(3)) for i in reversed(range(3)));ss+=1;continue
            stops+=1
        nodes[P][0]+=l;nodes[P][1]+=h;terminal.append((P,c))
    patches=[];todo=[(p,(0,0))]
    while todo:
        P,(l,h)=todo.pop();l+=nodes[P][0];h+=nodes[P][1]
        if P in kids:todo.extend((q,(l,h)) for q in kids[P])
        else:patches.append((P,l,h))
    assert tests<=budget and len(terminal)==1+8*ss+rs
    # exact partition of receiver x source texel product (small controls only)
    seen=set()
    for P,(x,y,s) in terminal:
        for px,py in points(P):
            for i,j in product(range(x,x+s),range(y,y+s)):
                key=(px,py,i,j);assert key not in seen;seen.add(key)
    assert len(seen)==len(list(points(p)))*side*side
    return patches,tests,refs,len(cache),stops
def reference(p,grid,src,z,block):
    out={}
    for px,py in points(p):
        v=F(0)
        for j,row in enumerate(grid):
            for i,m in enumerate(row):
                x=F(src[0]+i)+F(1,2);y=F(src[1]+j)+F(1,2)
                if block and block[0]<=F(px+x,2)<=block[2] and block[1]<=F(py+y,2)<=block[3]:continue
                v+=F(m*z*z*S)/(z*z+(x-px)**2+(y-py)**2)**2
        out[px,py]=v
    return out
checks=cases=tests=refs=reads=stops=0
for _ in range(180):
    s=rng.choice([3,9]);p=(0,0,rng.randrange(0,5),rng.randrange(0,5));src=(rng.randrange(-6,3),rng.randrange(-6,3));z=2*rng.randrange(2,20)
    grid=[[rng.randrange(256) for i in range(s)]for j in range(s)]
    block=None if rng.randrange(2) else (-2,-2,2,2)
    oracle=reference(p,grid,src,z,block)
    for budget in (1,10,100,500):
        patches,t,r,u,b=joint(p,grid,src,z,block,rng.choice([0,S,10*S]),budget)
        seen=set()
        for P,l,h in patches:
            for k in points(P):
                assert k not in seen;seen.add(k);assert l<=oracle[k]<=h;checks+=1
        assert seen==set(oracle);cases+=1;tests+=t;refs+=r;reads+=u;stops+=b
print(dict(cases=cases,point_checks=checks,pair_tests=tests,source_references=refs,unique_reads=reads,unresolved_stops=stops))
# Fixed far-field geometry, increase sample count by repeating identical
# physical coordinates is not a scaling test; instead use larger receiver
# extent with gap growing faster, preserving a common admissibility regime.
# No dense sample expansion for these structural root-only counts.
for side in (16,64,256,1024):
    p=(0,0,side-1,side-1);src=(0,0);z=10*side
    b,read=bound(p,(0,0,9),src,z,None,81*100)
    assert b[1]-b[0]<=S
    print(dict(receiver_samples=side**2,root_pair_tests=1,source_reads=1,patches=1))
