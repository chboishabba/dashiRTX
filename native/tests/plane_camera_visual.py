"""Independent sampled-pupil and projection precision control; no native execution."""
from pathlib import Path
from io import BytesIO
from base64 import b64encode
from random import Random
from fractions import Fraction as F
from PIL import Image
import mpmath as mp
from plane_camera_reference import layout, rect, PITCH, XYZ, xyz_box
from plane_water_reference import facet, sample, Q
from plane_region_reference import Tree
import plane_region_reference as region
from plane_clip_reference import integrate

M=[([25662,-12173,-3948],7918),([-851781,1648619,36519],878810),([705,-2585,13395],12673)]
mp.mp.dps=55

def code(x):
    x=max(F(0),min(F(1),x));v=mp.mpf(x.numerator)/x.denominator
    y=mp.mpf('12.92')*v if v<=mp.mpf('0.0031308') else mp.mpf('1.055')*v**(mp.mpf(1)/mp.mpf('2.4'))-mp.mpf('.055')
    return int(mp.floor(255*y+mp.mpf('.5')))

def codes(f):
    box=xyz_box(f);low=[];high=[];preview=[]
    for row,d in M:
        l=sum(w*box[j][w<0] for j,w in enumerate(row))/d
        h=sum(w*box[j][w>=0] for j,w in enumerate(row))/d
        low.append(code(l));high.append(code(h))
        preview.append(code(sum(w*x for w,x in zip(row,XYZ))*sum(f)/(2*d)))
    return tuple(preview),low==high

def png(data,w):
    palette=sorted(set(data));assert len(palette)<=256
    idx={v:i for i,v in enumerate(palette)};im=Image.new('P',(w,w));im.putpalette([v for c in palette for v in c])
    im.putdata([idx[v] for v in data]);im=im.transpose(Image.Transpose.FLIP_TOP_BOTTOM).resize((w*8,w*8),Image.Resampling.NEAREST)
    bits=next(b for b in (1,2,4,8) if len(palette)<=2**b)
    buf=BytesIO();im.save(buf,format='PNG',optimize=True,bits=bits)
    return b64encode(buf.getvalue()).decode()

def shift_control():
    rng=Random(369);checks=0;pupil=[(0,0,2),(4000,0,1),(-4000,0,1),(0,4000,1),(0,-4000,1)]
    for _ in range(100):
        w=rng.randrange(2,15);h=rng.randrange(2,15);dx=rng.randrange(-w+1,w);dy=rng.randrange(-h+1,h)
        base=(rng.randrange(-10000,10000),rng.randrange(-10000,10000))
        _,old,_=layout(w,h,40000,pupil,base)
        _,new,_=layout(w,h,40000,pupil,(base[0]-PITCH*dx,base[1]-PITCH*dy))
        for y in range(h):
            for x in range(w):
                if 0<=x-dx<w and 0<=y-dy<h:
                    assert old[(y-dy)*w+x-dx]==new[y*w+x];checks+=1
    print('exact principal-shift row identities',checks)

def precision_control():
    rng=Random(369);checks=0
    for _ in range(300):
        n=3;dx=2000;D=rng.randrange(10000,800001);h=[rng.randrange(-500,501) for _ in range(n*n)]
        j=rng.randrange(2*n*n);a,b=rng.choice([(1,2),(3,4),(15,16),(2,3)])
        for scale in (1,16,64,256,1024):
            p,e,tr,v,z,g=facet(n,j,dx,D,h,a,b,scale)
            eta=mp.mpf(a)/b;grad=[mp.mpf(x)/dx for x in g];norm=mp.sqrt(1+sum(x*x for x in grad));ci=1/norm
            ct=mp.sqrt(1-eta*eta*(1-ci*ci));nn=[-x/norm for x in grad]
            out=[(eta*ci-ct)*x for x in nn];down=eta-(eta*ci-ct)*ci
            for i in range(3):
                for k in range(2):
                    truth=(v[i][k]*dx+(D+z[i])*out[k]/down)*scale
                    assert p[i][k]-mp.mpf('1e-40')<=truth<=p[i][k]+e+mp.mpf('1e-40');checks+=1
                    lo=min(x[k] for x in p)-e;hi=max(x[k] for x in p)+e
                    assert lo//scale-mp.mpf('1e-40')<=truth/scale<=-(-hi//scale)+mp.mpf('1e-40');checks+=1
    print('high-precision endpoint and world support checks',checks)

def make_frame(time,focus,scale,cache):
    n=18;D=800000;w=26;d=8;den=Q*4**d;base=(-8000,-8000)
    pupil=[(0,0,2),(8000,0,1),(-8000,0,1),(0,8000,1),(0,-8000,1)]
    h=sample(n,PITCH,D,time);tree=Tree(n,[facet(n,j,PITCH,D,h,projection_scale=scale) for j in range(2*n*n)])
    _,rows,rev=layout(w,w,focus,pupil,base);reused=len(set(cache)&set(rev));stats=[0,0,0]
    def track(*args):
        a,b,c,v,f=integrate(*args);stats[0]+=c;stats[1]+=v;stats[2]+=f;return a,b,c,v,f
    region.integrate=track
    try:cache={k:cache[k] if k in cache else tuple(tree.pull(tuple((a*scale,b*scale) for a,b in rect(k)),d)[0]) for k in rev}
    finally:region.integrate=integrate
    fs=[];image=[];status=[]
    for row in rows:
        f=tuple(F(sum(cache[k][i]*v for k,v in row),2*den*sum(v for _,v in row)) for i in range(2))
        rgb,a=codes(f);fs.append(f);image.append(rgb);status.append((231,244,240) if a else (198,72,151))
    count=sum(p==(231,244,240) for p in status);peak=float(max(f[0] for f in fs))
    print('frame',time,focus,scale,'demands',len(cache),'reused',reused,'single-code reference',count,'peak lower',peak,'sum width',float(sum(b-a for a,b in fs)),'clip/guard,fallback nodes,fallbacks',stats)
    return (time,focus,scale,len(cache),reused,count,image,status,peak),cache,fs

def render():
    shift_control();precision_control();frames=[];old=None
    for scale in (1,16,64,256,1024):
        info,cache,fs=make_frame(0.,20000,scale,{})
        if old is None:old=fs
        else:assert all(a<=d and c<=b for (a,b),(c,d) in zip(old,fs))
        if scale==1:frames.append(('Whole-unit projection',info))
        if scale==64:frames.append(('Subunit projection',info));saved=cache
    info,_,_=make_frame(0.,40000,64,saved);frames.append(('Defocused',info))
    info,_,_=make_frame(.025,40000,64,{});frames.append(('Moving surface',info))
    s=['<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" viewBox="0 0 1010 670" font-family="sans-serif" fill="#193343">',
       '<rect width="1010" height="670" fill="#f7fafc"/>',
       '<text x="24" y="33" font-size="23">Camera-conditioned water caustics</text>',
       '<text x="24" y="57" font-size="13">Independent finite-pupil reference • 26 × 26 pixels • two illustrative CIE wavelengths</text>']
    for col,(name,(time,focus,scale,demands,reused,count,img,status,peak)) in enumerate(frames):
        x=24+col*247
        s.append(f'<text x="{x}" y="90" font-size="16">{name}</text>')
        s.append(f'<text x="{x}" y="110" font-size="12">t={time:.3f}s · focus={focus/1000:g}mm · grid {scale}×</text>')
        for y,data in [(120,img),(385,status)]:
            s.append(f'<image x="{x}" y="{y}" width="208" height="208" xlink:href="data:image/png;base64,{png(data,26)}"/>')
        s.append(f'<text x="{x}" y="347" font-size="12">{demands} footprints · {reused} reused</text>')
        s.append(f'<text x="{x}" y="365" font-size="12">Peak lower irradiance {peak:.2f}×</text>')
        s.append(f'<text x="{x}" y="612" font-size="12">Reference single-code {count}/676</text>')
    s.extend(['<text x="24" y="638" font-size="12">Top: midpoint preview. Bottom: pale = one reference code; magenta = interval crosses a code boundary.</text>',
              '<text x="24" y="655" font-size="11">Fixed normalized exposure, finite discrete pupil; not native admission or a certified smooth physical water solution.</text>','</svg>'])
    return '\n'.join(s)+'\n'

if __name__=='__main__':Path(__file__).with_name('plane_camera.svg').write_text(render())
