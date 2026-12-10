"""Finite sampled visual reference for oriented_visual_demo.rs; NOT native or certified."""
import base64, struct, zlib
from pathlib import Path
import numpy as np

# Same geometry and synthetic three point-energy bands as the Rust demo.
PATCHES = [([0,0,0],[12,0,0],[0,12,0]),([0,13,1],[12,0,0],[0,0,8]),
           ([-1,0,1],[0,12,0],[0,0,8]),([13,12,1],[0,-12,0],[0,0,8]),
           ([4,5,10],[0,3,0],[4,0,0])]
RHO = np.array([[5,5,5],[5,5,5],[1,2,7],[7,3,1],[0,0,0]])/8
# Official bundled CIE 1931 point samples: 450, 550, 610 nm.
CIE = np.array([[.3362,.038,1.77211],[.4334499,.9949501,.008749999],[1.0026,.503,.00034]])
XYZ_RGB = np.array([[3.24096994,-1.53738318,-.49861076],[-.96924364,1.8759675,.04155506],[.05563008,-.20397696,1.05697151]])
N=12; W=96; H=64

def geometry(x):
    return [tuple(map(lambda v:np.array(v,dtype=float),p)) for p in PATCHES+[( [x,4,3],[4,0,0],[0,4,0])]]

def intersect(o,d,p):
    a,u,v=p;n=np.cross(u,v);n/=np.linalg.norm(n)
    den=d@n;num=(a-o)@n
    with np.errstate(divide='ignore',invalid='ignore'):
        t=np.where(np.abs(den)>1e-12,num/den,np.inf)
        safe=np.where(np.isfinite(t),t,0)
        q=o+safe[...,None]*d-a
        s=q@u/(u@u);r=q@v/(v@v)
    valid=np.isfinite(t)&(t>1e-9)&(s>=0)&(s<=1)&(r>=0)&(r<=1)
    return np.where(valid,t,np.inf),s,r,den<0

def render(x):
    ps=geometry(x);uv=(np.arange(N)+.5)/N
    a,b=np.meshgrid(uv,uv,indexing='ij');a=a.ravel();b=b.ravel()
    points=[];normals=[];areas=[]
    for o,u,v in ps[:5]:
        c=np.cross(u,v);area=np.linalg.norm(c)
        points.extend(o+a[:,None]*u+b[:,None]*v)
        normals.extend([c/area]*(N*N));areas.extend([area/(N*N)]*(N*N))
    p=np.array(points);n=np.array(normals);areas=np.array(areas)
    owner=np.repeat(np.arange(5),N*N);d=p[None,:,:]-p[:,None,:]
    rr=np.sum(d*d,axis=-1);safe=np.where(rr>0,rr,1)
    a=np.maximum(np.einsum('ijk,ik->ij',d,n),0)
    b=np.maximum(-np.einsum('ijk,jk->ij',d,n),0)
    K=a*b*areas[None,:]/(np.pi*safe**2)
    K[owner[:,None]==owner[None,:]]=0
    for j,patch in enumerate(ps):
        t,_,_,_=intersect(p[:,None,:],d,patch)
        K[(t<1-1e-9)&(owner[:,None]!=j)&(owner[None,:]!=j)]=0
    rho=RHO[owner];e=np.zeros_like(rho);e[owner==4]=.5
    q=float(np.max(K.sum(axis=1)[:,None]*rho));assert q<1
    f=e.copy()
    for _ in range(40):f=e+rho*(K@f)
    residual=float(np.max(np.abs(f-e-rho*(K@f))))
    yy,xx=np.meshgrid(np.arange(H),np.arange(W),indexing='ij')
    ray=np.stack((18*(xx+.5)/W-9,np.full_like(xx,20),12-14*(yy+.5)/H-7),axis=-1)
    origin=np.array([6.,-10.,7.]);best=np.full((H,W),np.inf);energy=np.zeros((H,W,3))
    for j,patch in enumerate(ps):
        t,s,r,front=intersect(origin,ray,patch);take=t<best;best=np.minimum(best,t)
        energy[take]=0
        if j<5:
            si=np.clip((s*N).astype(int),0,N-1);ri=np.clip((r*N).astype(int),0,N-1)
            visible=take&front;energy[visible]=f[j*N*N+si[visible]*N+ri[visible]]
    rgb=np.clip((energy@CIE)@XYZ_RGB.T,0,1)
    rgb=np.where(rgb<=.0031308,12.92*rgb,1.055*rgb**(1/2.4)-.055)
    return np.rint(255*rgb).astype(np.uint8),q,residual

def png(im):
    h,w,_=im.shape
    def chunk(tag,b):return struct.pack('>I',len(b))+tag+b+struct.pack('>I',zlib.crc32(tag+b)&0xffffffff)
    raw=b''.join(b'\0'+row.tobytes() for row in im)
    return b'\x89PNG\r\n\x1a\n'+chunk(b'IHDR',struct.pack('>IIBBBBB',w,h,8,2,0,0,0))+chunk(b'IDAT',zlib.compress(raw,9))+chunk(b'IEND',b'')

def run(out):
    a,q,r=render(4);b,q2,r2=render(7)
    delta=np.max(np.abs(a.astype(int)-b.astype(int)),axis=-1)
    panels=[base64.b64encode(png(im)).decode() for im in (a,b)]
    svg='<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" viewBox="0 0 816 346">\n'
    svg+='<rect width="816" height="346" fill="#151922"/><g fill="#f3f4f6" font-family="sans-serif"><text x="16" y="23" font-size="16">RTX finite sampled reference — NOT native / certified</text><text x="16" y="49" font-size="12">Blocker x=4</text><text x="416" y="49" font-size="12">Blocker x=7</text></g>\n'
    for x,p in zip((16,416),panels):svg+=f'<image x="{x}" y="58" width="384" height="256" style="image-rendering:pixelated" xlink:href="data:image/png;base64,{p}"/>\n'
    svg+=f'<text x="16" y="334" fill="#d1d5db" font-size="11" font-family="sans-serif">720 quadrature sites / 3 spectral bands / {np.count_nonzero(delta)} changed pixels / floating-point reference</text></svg>\n'
    Path(out).write_text(svg)
    print(dict(sites=5*N*N,pixels=W*H,changed=int(np.count_nonzero(delta)),q=(q,q2),residual=(r,r2)))
if __name__=='__main__':
    import sys
    run(sys.argv[1] if len(sys.argv)>1 else 'oriented_visual_reference.svg')
