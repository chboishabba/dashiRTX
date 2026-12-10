"""Independent bounded sparse chirp and centered selected-bin replay."""
from rtx_bounded_chirp_model import *
from rtx_bounded_fourier_model import exact_box

class Grammar:
    def __init__(self,depth,value):
        self.depth=depth;self.nodes=[value];self.id=0
    def edit(self,x,y,value):
        def rec(i,h,x,y):
            if not h:
                self.nodes.append(value);return len(self.nodes)-1
            n=3**(h-1);node=self.nodes[i]
            cs=list(node) if len(node)==9 else [i]*9
            k=(y//n)*3+x//n;cs[k]=rec(cs[k],h-1,x%n,y%n)
            self.nodes.append(tuple(cs));return len(self.nodes)-1
        self.id=rec(self.id,self.depth,x,y)
    def at(self,x,y):
        i=self.id
        for h in range(self.depth,0,-1):
            node=self.nodes[i];n=3**(h-1)
            if len(node)==9:i=node[(y//n)*3+x//n]
            x%=n;y%=n
        return self.nodes[i]

class Memo:
    def __init__(self,g,allow):self.g=g;self.allow=allow;self.memo={}
    def fold(self,f,q,budget=100000):
        self.misses=self.hits=self.reductions=0
        def rec(i,h,f,q):
            if not h:f=((0,0),)*2;q=((0,0),)*3
            key=i,h,tuple(f),tuple(q)
            if key in self.memo:self.hits+=1;return self.memo[key]
            if self.misses>=budget:raise ValueError('summary budget')
            self.misses+=1;node=self.g.nodes[i];curv=sum(max(map(abs,v)) for v in q)
            if not h:out=[node,ZERO,ZERO];mass=norm(node)
            elif 0<curv<=self.allow:
                out,mass=rec(i,h,f,((0,0),)*3)
                e=mul(mul(exact(curv),exact(6908435304716)),mass)[1]
                out=[tuple((l-e,r+e) for l,r in a) for a in out];self.reductions+=1
            else:
                out=[ZERO]*3;mass=(0,0);cs=node if len(node)==9 else [i]*9
                for j,child in enumerate(cs):
                    x,y=ratio(2*(j%3-1),3),ratio(2*(j//3-1),3)
                    p=phase(add(dot(f,[x,y]),quad(q,x,y)))
                    nf=[div(add(add(f[0],times(mul(q[0],x),2)),mul(q[1],y)),3),div(add(add(f[1],mul(q[1],x)),times(mul(q[2],y),2)),3)]
                    m,a=rec(child,h-1,nf,[div(v,9) for v in q])
                    local=[m[0],cadd(cmul(m[0],real(x)),tuple(div(v,3) for v in m[1])),cadd(cmul(m[0],real(y)),tuple(div(v,3) for v in m[2]))]
                    out=[cadd(b,tuple(div(v,9) for v in cmul(p,c))) for b,c in zip(out,local)]
                    mass=add(mass,div(a,9))
                mass=up(mass)
            self.memo[key]=out,mass;return out,mass
        return rec(self.g.id,self.g.depth,f,q)

def direct(g,f,q):
    n=3**g.depth;v=[mp.mpc(0)]*3
    f=[mp.mpf(x[0])/S for x in f];q=[mp.mpf(x[0])/S for x in q]
    for y in range(n):
        for x in range(n):
            a=g.at(x,y);u,w=mp.mpf(2*x+1-n)/n,mp.mpf(2*y+1-n)/n
            z=mp.mpc(a[0][0],a[1][0])/S*mp.exp(2j*mp.pi*(f[0]*u+f[1]*w+q[0]*u*u+q[1]*u*w+q[2]*w*w))
            for k,t in enumerate([1,u,w]):v[k]+=z*t
    return [z/n**2 for z in v]

def main():
    mp.mp.dps=65;rng=Random(369);checks=0;aligned=0
    g=Grammar(4,ONE);m=Memo(g,S//1000)
    f=[exact(13*S),exact(-7*S)];q=[exact(S//8),exact(-S//16),exact(S//32)]
    for edit in [None,(0,0),(80,80),(40,40)]:
        if edit:g.edit(*edit,exact_box(-S,S//2))
        a,mass=m.fold(f,q);cold=m.misses;hits=m.hits;reductions=m.reductions
        assert all(inside(x,y) for x,y in zip(a,direct(g,f,q)));checks+=3
        assert m.fold(f,q,1)==(a,mass) and m.misses==0
        fresh=Memo(g,S//1000);assert fresh.fold(f,q)==(a,mass)
        print('edit',edit,'new',cold,'hits',hits,'cold rebuild',fresh.misses,'reductions',reductions)
        if edit:assert cold<fresh.misses
    for depth in [1,2,3]:
        n=3**depth
        for _ in range(8):
            g=Grammar(depth,ONE)
            for j in range(5):g.edit(rng.randrange(n),rng.randrange(n),exact_box(rng.randrange(-S,S),rng.randrange(-S,S)))
            f=[exact(rng.randrange(-20*S,20*S)) for j in range(2)];q=[exact(rng.randrange(-S,S)) for j in range(3)]
            m=Memo(g,S//1000);a,_=m.fold(f,q)
            assert all(inside(x,y) for x,y in zip(a,direct(g,f,q)));checks+=3
    # Nonzero centered character bins, including negative and aliased indices.
    for depth in [1,2,3]:
        n=3**depth;g=Grammar(depth,ONE)
        for j in range(8):g.edit(rng.randrange(n),rng.randrange(n),exact_box(rng.randrange(-S,S),rng.randrange(-S,S)))
        base=[exact(3*S),exact(-2*S)];q=[exact(S//8),exact(-S//16),exact(S//32)]
        field=[g.at(x,y) for y in range(n) for x in range(n)]
        data,_=prep(field,n,base,q)
        for mx,my in [(1,2),(-1,3),(n+1,-n-2),(2*n+3,-2*n-1),(0,-1)]:
            got=[]
            for plane in data:
                col=[selected(plane[y*n:(y+1)*n],[3]*depth,[(-mx)%n])[0][0] for y in range(n)]
                v=selected(col,[3]*depth,[(-my)%n])[0][0]
                got.append(cmul(tuple(div(z,n*n) for z in v),root((mx+my)*(1-n),2*n)))
            f=[add(base[0],ratio(mx,2)),add(base[1],ratio(my,2))]
            assert all(inside(a,b) for a,b in zip(got,direct(g,f,q)));aligned+=3
    # Exact reciprocal of a binary64 value vs prior intermediate rounding.
    for wl in [400e-9,550e-9,700e-9,0.001,0.5]:
        t=F(wl);a=ratio(t.denominator,t.numerator);b=quot(exact(S),ratio(t.numerator,t.denominator))
        assert a[0]<=S/t<=a[1] and a[1]-a[0]<=1 and b[0]<=a[0]<=a[1]<=b[1]
        print('wavelength',wl,'reciprocal grid width',a[1]-a[0],'old width',b[1]-b[0])
    try:Memo(Grammar(2,ONE),0).fold(f,q,1)
    except ValueError:pass
    else:raise AssertionError('budget')
    print('sparse moment checks',checks,'nonzero aligned checks',aligned,'budget refusal passed')
if __name__=='__main__':main()
