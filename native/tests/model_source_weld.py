from fractions import Fraction as F
from random import Random
from itertools import product
r=Random(369)
class DAG:
 def __init__(self,depth):
  self.d=depth; self.nodes=[]; self.summ=[]
 def add(self,node):
  if isinstance(node,int): h,s=0,node
  else:
   h=1+max(self.summ[i][0] for i in node)
   s=sum(self.summ[i][1]*9**(h-1-self.summ[i][0]) for i in node)
  self.nodes.append(node);self.summ.append((h,s));return len(self.nodes)-1
 def value(self,id,x,y,side):
  n=self.nodes[id]
  if isinstance(n,int):return n
  q=side//3;return self.value(n[(y//q)*3+x//q],x%q,y%q,q)
 def cell(self,id,x,y,side,w):
  n=self.nodes[id];h,s=self.summ[id]
  if side==w:
   k=0
   while w>1:w//=3;k+=1
   return s*9**(k-h)
  if isinstance(n,int):return n*w*w
  q=side//3;return self.cell(n[(y//q)*3+x//q],x%q,y%q,q,w)
 def edit(self,id,x,y,side,new):
  if side==1:return new
  n=self.nodes[id];cs=[id]*9 if isinstance(n,int) else list(n);q=side//3;j=(y//q)*3+x//q
  cs[j]=self.edit(cs[j],x%q,y%q,q,new);return self.add(tuple(cs))
def cover(rect,side):
 a,b,c,d=rect;stack=[(0,0,side)]
 while stack:
  x,y,s=stack.pop()
  if x+s<=a or y+s<=b or x>=c or y>=d:continue
  if a<=x and b<=y and x+s<=c and y+s<=d:yield x,y,s;continue
  q=s//3;stack.extend((x+i*q,y+j*q,q) for i,j in product(range(3),repeat=2))
checks=edits=refs=unique=affected=full=0
for trial in range(120):
 dep=r.randrange(1,5);side=3**dep;g=DAG(dep)
 ids=[g.add(r.randrange(256)) for _ in range(4)]
 for h in range(dep):ids=[g.add(tuple(r.choice(ids) for _ in range(9))) for _ in range(4)]
 root=ids[0];dense=[[g.value(root,x,y,side) for x in range(side)]for y in range(side)]
 rects=[]
 for i in range(15):
  a,c=sorted(r.sample(range(side+1),2));b,d=sorted(r.sample(range(side+1),2));rects.append((a,b,c,d))
 rects+=rects[:5];covers=[list(cover(q,side))for q in rects];inc={}
 for i,cs in enumerate(covers):
  for c in cs:inc.setdefault(c,[]).append(i)
 refs+=sum(map(len,covers));unique+=len(inc)
 def oracle(q):a,b,c,d=q;return sum(sum(row[a:c])for row in dense[b:d])
 vals=[sum(g.cell(root,*c[:2],side,c[2])for c in cs)for cs in covers]
 assert vals==list(map(oracle,rects));checks+=len(vals)
 for _ in range(8):
  x,y=r.randrange(side),r.randrange(side);new=r.randrange(256);delta=new-dense[y][x];dense[y][x]=new
  before=len(g.nodes);root=g.edit(root,x,y,side,g.add(new));assert len(g.nodes)-before==dep+1
  touched=[];s=1
  for h in range(dep+1):touched+=inc.get((x//s*s,y//s*s,s),[]);s*=3
  assert len(touched)==len(set(touched))
  for i in touched:vals[i]+=delta
  assert vals==list(map(oracle,rects));checks+=len(vals);edits+=1;affected+=len(touched);full+=len(vals)
print('source',dict(checks=checks,edits=edits,references=refs,unique=unique,affected=affected,full=full))
# Pointwise exact controls for mass-weighted regional bound; four samples per
# texel provide an independent discrete quadrature control, not an integral proof.
S=1<<40;checks=0;root_width=leaf_width=0;zero=0
for _ in range(400):
 side=r.choice([3,9]);z=r.randrange(2,40);ox,oy=r.randrange(-10,11),r.randrange(-10,11)
 src=[[r.randrange(256)for x in range(side)]for y in range(side)]
 block=None if r.randrange(2) else (r.randrange(-4,4),r.randrange(-4,4),r.randrange(4,8),r.randrange(4,8))
 def bound(x,y,s):
  a,b=x-ox,x+s-ox;c,d=y-oy,y+s-oy
  near=z*z+(0 if a<=0<=b else min(a*a,b*b))+(0 if c<=0<=d else min(c*c,d*d))
  far=z*z+max(a*a,b*b)+max(c*c,d*d)
  vis=1
  if block:
   lo=[F(ox+x,2),F(oy+y,2)];hi=[F(ox+x+s,2),F(oy+y+s,2)]
   if any(hi[i]<block[i] or lo[i]>block[i+2]for i in range(2)):vis=1
   elif all(lo[i]>=block[i] and hi[i]<=block[i+2]for i in range(2)):vis=0
   else:vis=2
  if vis==0:return 0,0
  n=s*s*z*z*S; l=n//(far*far) if vis==1 else 0;h=-(-n//(near*near));mass=sum(sum(row[x:x+s])for row in src[y:y+s]);count=s*s
  return l*mass//count,-(-h*mass//count)
 coarse=bound(0,0,side);leaves=[bound(x,y,1)for y in range(side)for x in range(side)];fine=(sum(l for l,h in leaves),sum(h for l,h in leaves))
 actual=F(0)
 for y,x in product(range(side),repeat=2):
  for dy,dx in product([F(1,4),F(3,4)],repeat=2):
   px=x+dx;py=y+dy
   if block and block[0]<=F(ox+px,2)<=block[2] and block[1]<=F(oy+py,2)<=block[3]:continue
   actual+=F(src[y][x]*z*z*S,4)/(z*z+(px-ox)**2+(py-oy)**2)**2
 assert coarse[0]<=actual<=coarse[1] and fine[0]<=actual<=fine[1];checks+=2
 root_width+=coarse[1]-coarse[0];leaf_width+=fine[1]-fine[0];zero+=coarse==(0,0)
print('regional',dict(checks=checks,root_width=root_width,leaf_width=leaf_width,blocked=zero))
