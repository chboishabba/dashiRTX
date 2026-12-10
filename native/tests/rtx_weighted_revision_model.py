"""Independent Q40 enclosure vs exact finite positive transport.
No native range, continuum, geometry or hardware qualification.
"""
from fractions import Fraction as F
from random import Random

S=1<<40
Z=(0,0)
O=(S,S)
def exact(x): return (x,x)
def add(a,b): return a[0]+b[0],a[1]+b[1]
def sub(a,b): return a[0]-b[1],a[1]-b[0]
def mul(a,b):
    p=[x*y for x in a for y in b]
    return min(p)//S,-(-max(p)//S)
def div(a,b):
    assert b[0]>0 and b[0]==b[1]
    return a[0]*S//b[0],-(-a[1]*S//b[0])
def total(xs):
    a=Z
    for x in xs:a=add(a,x)
    return a
def meet(a,b):
    z=max(a[0],b[0]),min(a[1],b[1]);assert z[0]<=z[1];return z
def contains(a,x): return F(a[0],S)<=x<=F(a[1],S)
def certificate(a,e):
    n=len(e);w=[O]*n
    for k in range(65):
        rows=[exact(total(mul(exact(a[i][j][1]),w[j]) for j in range(n))[1]) for i in range(n)]
        q=max(div(rows[i],w[i])[1] for i in range(n))
        if q<S:
            r=div(exact(max(div(exact(e[i][1]),w[i])[1] for i in range(n))),exact(S-q))
            return w,q,rows,[exact(mul(x,r)[1]) for x in w],k
        w=[exact(add(x,O)[1]) for x in rows]
        if max(x[1] for x in w)>S*(1<<20):break
    return None

def solve(a,e):
    n=len(e);m=[[F(i==j)-F(a[i][j],S) for j in range(n)]+[F(e[i],S)] for i in range(n)]
    for i in range(n):
        d=m[i][i];m[i]=[x/d for x in m[i]]
        for j in range(n):
            if j!=i:
                d=m[j][i];m[j]=[x-d*y for x,y in zip(m[j],m[i])]
    return [r[-1] for r in m]

def bounds(a,n):
    return [[(min(sum(a[x][y] for y in range(2*j,2*j+2)) for x in range(2*i,2*i+2)),
              max(sum(a[x][y] for y in range(2*j,2*j+2)) for x in range(2*i,2*i+2)))
             for j in range(n)] for i in range(n)]

def run():
    rng=Random(369);weighted=checks=edits=positive=negative=unchanged=0
    # Explicit failure of unweighted comparison, successful weighted certificate.
    star=[[Z,exact(3*S//4),exact(3*S//4)],[exact(S//8),Z,Z],[exact(S//8),Z,Z]]
    c=certificate(star,[O]*3);assert c and c[4]>0
    assert certificate([[Z,O,O],[O,Z,O],[O,O,Z]],[O]*3) is None
    for trial in range(100):
        n=rng.randrange(3,7);N=2*n
        # Non-normal star, plus small off-star couplings. Distinct cell
        # rows and columns, all entries dyadic. Complete row mass varies.
        a=[[0]*N for _ in range(N)]
        for x in range(N):
            for j in range(n):
                i=x//2
                if i==j:continue
                base=3*S//4 if i==0 else S//16 if j==0 else S//128
                m=base-rng.randrange(4)*base//32
                p=rng.randrange(1,8)*m//8
                a[x][2*j]=p;a[x][2*j+1]=m-p
        e=[exact(rng.randrange(1,9)*S//8) for _ in range(n)]
        A=bounds(a,n);c=certificate(A,e);assert c
        weighted+=c[4]>0
        fields=[(e[i][0],c[3][i][1]) for i in range(n)]
        for step in range(12):
            # Tighten the old pointwise surface hulls before each revision.
            for _ in range(5):
                fields=[meet(fields[i],add(e[i],total(mul(A[i][j],fields[j]) for j in range(n)))) for i in range(n)]
            old=solve(a,[e[i//2][0] for i in range(N)])
            for x in range(N):assert contains(fields[x//2],old[x]);checks+=1
            new=[r[:] for r in a];E=e[:];d=[Z]*n
            if step%4==0:
                i=rng.randrange(n);E[i]=exact(e[i][0]+S//8);d[i]=sub(E[i],e[i]);positive+=1
            elif step%4==1:
                i=rng.randrange(n);E[i]=exact(max(0,e[i][0]-S//8));d[i]=sub(E[i],e[i]);negative+=1
            elif step%4==2:
                i,j=rng.sample(range(n),2)
                for x in range(2*i,2*i+2):
                    for y in range(2*j,2*j+2):new[x][y]//=2
                # Actual signed difference bounded from two integrals of same old field.
                d[i]=sub(mul(bounds(new,n)[i][j],fields[j]),mul(A[i][j],fields[j]))
            else:unchanged+=1
            B=bounds(new,n);cert=certificate(B,E);assert cert
            w,q,rows,caps,_=cert
            norm=[div(d[i],w[i]) for i in range(n)]
            v=div((min(0,min(x[0] for x in norm)),max(0,max(x[1] for x in norm))),exact(S-q))
            shift=[meet(mul(v,w[i]),add(d[i],mul(v,(0,rows[i][1])))) for i in range(n)]
            next_fields=[meet((E[i][0],caps[i][1]),add(fields[i],shift[i])) for i in range(n)]
            truth=solve(new,[E[i//2][0] for i in range(N)])
            for x in range(N):
                assert contains(shift[x//2],truth[x]-old[x]);checks+=1
                assert contains(next_fields[x//2],truth[x]);checks+=1
            if step%4==0:assert all(x[0]>=0 for x in shift)
            if step%4==1:assert all(x[1]<=0 for x in shift)
            if step%4==3:assert next_fields==fields and all(x==Z for x in shift)
            a,A,e,fields=new,B,E,next_fields;edits+=1
    print(dict(fixtures=100,weighted_admissions=weighted,revisions=edits,inclusions=checks,
               positive=positive,negative=negative,unchanged=unchanged))
if __name__=='__main__':run()
