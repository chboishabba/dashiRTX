# Deterministic independent block payload model, not native packet timing.
import random
rng=random.Random(3679)
def digits(x):
 d=[]
 for _ in range(6):
  a=x%3;t=-1 if a==2 else a;d.append(t);x=(x-t)//3
 assert x==0
 return d
for a in range(256):
 for b in range(256):
  assert sum(v*3**k for k,v in enumerate(digits(a-b)))==a-b
def mask_bytes(m,n):return m.to_bytes((n+7)//8,'little')
def chart(x,p):
 n=len(x);raw=bytes([0])+x
 if x==p:return min(raw,bytes([1,0]),key=len)
 mask=sum((a!=b)<<i for i,(a,b) in enumerate(zip(x,p)))
 sparse=bytes([2,0])+mask_bytes(mask,n)+bytes(a for a,b in zip(x,p) if a!=b)
 ds=[digits(a-b) for a,b in zip(x,p)]
 masks=[sum((d[k]!=0)<<i for i,d in enumerate(ds)) for k in range(6)]
 planes=sum((m!=0)<<k for k,m in enumerate(masks));t=bytearray([3,0,planes])
 for k,m in enumerate(masks):
  if not m:continue
  signs=[d[k]<0 for d in ds if d[k]]
  t+=mask_bytes(m,n)+mask_bytes(sum(s<<i for i,s in enumerate(signs)),len(signs))
 return min(raw,sparse,bytes(t),key=len)
def decode(c,p):
 n=len(p); tag=c[0]; pos=2
 if tag==0:return c[1:]
 if tag==1:return p
 def getmask(n):
  nonlocal pos
  width=(n+7)//8;v=int.from_bytes(c[pos:pos+width],'little');pos+=width
  assert v>>n==0;return v
 if tag==2:
  m=getmask(n);x=[]
  for i,a in enumerate(p):
   if (m>>i)&1:x.append(c[pos]);pos+=1
   else:x.append(a)
 else:
  planes=c[2];pos=3;rs=[0]*n
  for k in range(6):
   if not ((planes>>k)&1):continue
   mask=getmask(n);active=[i for i in range(n) if (mask>>i)&1]; signs=getmask(len(active))
   for j,i in enumerate(active):rs[i]+=(-1 if (signs>>j)&1 else 1)*3**k
  x=[a+r for a,r in zip(p,rs)]
 assert pos==len(c)
 return bytes(x)
counts=[0]*4; comp=0; src=0; total=0
for n in range(1,65):
 for i in range(200):
  p=bytes(rng.randrange(256) for _ in range(n));kind=i%5
  if kind==0:x=p
  elif kind==1:x=bytes(max(0,min(255,a+rng.choice([-1,1]))) for a in p)
  elif kind==2:x=bytes(rng.randrange(256) if rng.random()<.1 else a for a in p)
  elif kind==3:x=bytes(rng.randrange(256) for _ in p)
  else:x=bytes(max(0,min(255,a+3)) for a in p)
  c=chart(x,p); assert decode(c,p)==x; assert len(c)<=len(x)+1
  counts[c[0]]+=1;comp+=len(c);src+=len(x)+1;total+=n
print(dict(all_byte_pairs=65536,blocks=sum(counts),scalar_roundtrips=total,chosen_modes=counts,encoded_block_bytes=comp,raw_block_bytes=src))
