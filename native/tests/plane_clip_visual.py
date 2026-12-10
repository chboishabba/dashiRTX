"""Visual control of a single bounded affine source pullback; not a native render."""
from pathlib import Path
from plane_clip_reference import integrate
from plane_water_reference import bound, exact


def render():
    p=((0,0),(4000,0),(0,4000));r=((700,2900),(650,2500));e=1
    truth=exact(p,r);assert str(truth)=='309/800'
    rows=[]
    for d in (3,5):
        a,b,_=bound(p,e,r,d);lo,hi,*_=integrate(p,e,r,d)
        rows.extend([(f'Dyadic, depth {d}',a,b,4**d,'#607d94'),(f'Clipped, depth {d}',lo,hi,4**d,'#087f8c')])
    s=['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 940 450" font-family="sans-serif" fill="#193343">',
       '<rect width="940" height="450" fill="#f7fafc"/>',
       '<text x="24" y="32" font-size="23">Integrate the detector pullback, not the entire ray grid</text>',
       '<text x="24" y="55" font-size="13">Exact affine source control; 1-unit map-error bound; not a native image</text>',
       '<text x="35" y="92" font-size="15">Source triangle (scaled coordinates)</text>',
       '<g transform="translate(40 370) scale(.064 -.064)">',
       '<path d="M0 0 H4000 L0 4000 Z" fill="#e0e8ef" stroke="#607d94" stroke-width="22"/>',
       '<rect x="700" y="650" width="2200" height="1850" fill="none" stroke="#bd8028" stroke-width="22" stroke-dasharray="80 60"/>',
       '<path d="M700 650 H2900 V1100 L1500 2500 H700 Z" fill="#91d5d0" stroke="#087f8c" stroke-width="22"/>',
       '</g>',
       '<text x="94" y="286" font-size="13">Retained source area</text>',
       '<text x="40" y="402" font-size="13">Nominal mass = 309/800 = 0.38625</text>',
       '<text x="380" y="92" font-size="15">Flux enclosures, same geometry</text>']
    X=lambda v: 540+360*v
    s.append(f'<path d="M{X(float(truth)):.2f} 110 V335" stroke="#bd8028" stroke-dasharray="4 4"/>')
    for i,(label,a,b,den,color) in enumerate(rows):
        y=135+i*55;lo=X(a/den);hi=X(b/den)
        s.append(f'<text x="380" y="{y+4}" font-size="13">{label}</text>')
        s.append(f'<path d="M{lo:.2f} {y} H{hi:.2f}" stroke="{color}" stroke-width="7" stroke-linecap="round"/>')
        s.append(f'<text x="540" y="{y+20}" font-size="11">[{a}, {b}] / {den}</text>')
    s.append('<path d="M540 350 H900" stroke="#607d94"/>')
    for i in range(5):s.append(f'<text x="{540+90*i}" y="369" text-anchor="middle" font-size="11">{i/4:g}</text>')
    s.extend(['<text x="380" y="402" font-size="13">Orange: nominal exact source mass. Bounds include map uncertainty.</text>',
              '<text x="380" y="423" font-size="13">At depth 5: 43 clip/guard steps vs 365 dyadic visits (not timing).</text>','</svg>'])
    return '\n'.join(s)+'\n'

if __name__=='__main__':Path(__file__).with_name('plane_clip.svg').write_text(render())
