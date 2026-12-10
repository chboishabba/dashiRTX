"""Compact self-contained SVG of the independent 2D optical reference."""
from plane_water_reference import facet, sample, incidences, Q
from pathlib import Path
from PIL import Image
from io import BytesIO
from base64 import b64encode
from math import sqrt

def render():
    n=18;dx=2000;D=800000;edges=list(range(-8000,44001,1000));depth=5
    m=len(edges)-1;frames=[]
    for t in (0.,0.025):
        h=sample(n,dx,D,t);a=[[0,0] for _ in range(m*m)];nodes=0
        for j in range(2*n*n):
            for i,v,w in incidences(facet(n,j,dx,D,h),edges,depth):
                for k in range(2):a[i][k]+=v[k]
                nodes+=w
        a=[(2*x/(Q*4**depth),2*y/(Q*4**depth)) for x,y in a]
        frames.append((t,h,a,nodes))
    # A square-root display curve makes low flux visible; values and uncertainty
    # remain in linear irradiance units. Both frames share the same range.
    def png(values,w,kind):
        im=Image.new('P',(w,w));rgb=[]
        palette=[]
        for i in range(16):
            if kind=='height':
                t=abs(i-8)/8;c=(220,60,45) if i>=8 else (40,90,180)
                palette.extend(round(245*(1-t)+v*t) for v in c)
            else:
                t=i/15;palette.extend((round(255*t),round(210*t),round(100*t)))
        im.putpalette(palette)
        for val in values:
            if kind=='height':
                rgb.append(max(0,min(15,round(8+8*val/400))))
            else:
                t=sqrt(max(0,min(1,val/(40 if kind=='flux' else 10))))
                rgb.append(round(15*t))
        im.putdata(rgb);im=im.transpose(Image.Transpose.FLIP_TOP_BOTTOM)
        buf=BytesIO();im.save(buf,format='PNG',optimize=True,bits=4)
        return b64encode(buf.getvalue()).decode()
    s=['<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" viewBox="0 0 900 670" font-family="sans-serif" fill="#193343">','<rect width="900" height="670" fill="#f7fafc"/>','<text x="24" y="30" font-size="23">Moving 2D water: bounded refracted flux</text>','<text x="24" y="52" font-size="13">Independent planar model • selected gravity–capillary modes • not native renderer output</text>']
    for row,(t,h,a,nodes) in enumerate(frames):
        y=90+row*260
        s.append(f'<text x="24" y="{y-10}" font-size="15">t = {t:.3f} s · peak lower bound = {max(x for x,_ in a):.2f} × incident irradiance</text>')
        for col,(vals,w,kind,title) in enumerate([(h,n,'height','Surface height (±400 µm)'),([(x+z)/2 for x,z in a],m,'flux','Midpoint irradiance (0–40×)'),([z-x for x,z in a],m,'error','Enclosure width (0–10×)')]):
            x=24+col*292
            s.append(f'<image x="{x}" y="{y}" width="205" height="205" image-rendering="pixelated" xlink:href="data:image/png;base64,{png(vals,w,kind)}"/>')
            s.append(f'<text x="{x}" y="{y+222}" font-size="13">{title}</text>')
        print('frame',t,'peak lower',max(x for x,_ in a),'peak midpoint',max((x+y)/2 for x,y in a),'nodes',nodes)
    s.extend(['<text x="24" y="624" font-size="13">Surface: 36 × 36 mm. Detector: -8 to 44 mm on both axes; outside flux not shown.</text>','<text x="24" y="644" font-size="13">Flux/width use 16-step square-root display; width clipped at 10× for display.</text>','</svg>'])
    return '\n'.join(s)+'\n'

if __name__=='__main__':Path(__file__).with_name('plane_water.svg').write_text(render())
