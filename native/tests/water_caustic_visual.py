"""Visual reference for the restricted physical model; not native renderer output."""
from pathlib import Path
from water_caustic_reference import facet,accum,Q
from math import exp

def render():
    n=81;dx=1000;D=10000;edges=list(range(-1000,n*dx+1001,1000))
    r=[round(110*exp(-((j-22)/3)**2)) for j in range(n)]
    l=[round(-90*exp(-((j-43)/3)**2)) for j in range(n)]
    flat=accum([facet(j,dx,D,0,0) for j in range(n)],edges)
    frames=[]
    for step in (0,9):
        h=[r[(j-step)%n]+l[(j+step)%n] for j in range(n)]
        fs=[facet(j,dx,D,h[j],h[(j+1)%n]) for j in range(n)]
        m=accum(fs,edges)
        frames.append((step,h,fs,m))
    peak=max(abs((a+b-c-d)/(2*Q*Q)) for _,_,_,m in frames for (a,b),(c,d) in zip(m,flat))
    s=['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 900 510" font-family="sans-serif" fill="#193343">','<rect width="900" height="510" fill="#f7fafc"/>','<text x="30" y="32" font-size="22">Moving water: refracted flux changes from surface motion</text>','<text x="30" y="55" font-size="13">Linear wave-model control • planar Snell/Fresnel facets • independent numerical reference</text>']
    for col,(step,h,fs,m) in enumerate(frames):
        x0=35+col*435
        x=lambda v:round(x0+390*(v+1000)/(n*dx+2000),1)
        surf=lambda v:round(128-v/4,1)
        s.append(f'<text x="{x0}" y="88" font-size="17">Time step {step}</text>')
        s.append(f'<path d="M{x(0)} 128H{x(n*dx)}" stroke="#8196a0" stroke-dasharray="3 3"/>')
        ray=' '.join(f'M{x(j*dx)} 99V{surf(h[j])}L{x(fs[j][0][0])} 250' for j in range(0,n,3))
        s.append(f'<path d="{ray}" fill="none" stroke="#c68b24" stroke-opacity=".6"/>')
        pts=' '.join(f'{x(j*dx)},{surf(h[j%n])}' for j in range(n+1))
        s.append(f'<polyline points="{pts}" fill="none" stroke="#087d90" stroke-width="2"/>')
        s.append(f'<path d="M{x(-1000)} 250H{x(n*dx+1000)}" stroke="#193343"/>')
        s.append(f'<text x="{x0}" y="278" font-size="12">Change from flat water, same vertical scale</text>')
        pos=[];neg=[];err=[]
        for j,((a,b),(c,d)) in enumerate(zip(m,flat)):
            mid=(a+b-c-d)/(2*Q*Q);lo=(a-d)/(Q*Q);hi=(b-c)/(Q*Q)
            xx=x((edges[j]+edges[j+1])/2);y=round(365-mid/peak*65,1)
            (pos if mid>=0 else neg).append(f'M{xx} 365V{y}')
            err.append(f'M{xx} {round(365-lo/peak*65,1)}V{round(365-hi/peak*65,1)}')
        for p,c,w in [(pos,'#087d90',3),(neg,'#a95033',3),(err,'#d78924',1)]:
            s.append(f'<path d="{" ".join(p)}" fill="none" stroke="{c}" stroke-width="{w}"/>')
        s.append(f'<path d="M{x0} 365h390" stroke="#8196a0"/>')
    s.extend([f'<text x="35" y="445" font-size="13">Peak absolute midpoint change: {peak:.3f} incident-facet flux units. Amber = interval uncertainty.</text>','<text x="35" y="465" font-size="13">Teal: increased flux. Rust: decreased flux. Vertical geometry exaggerated; no strong fold claimed.</text>','<text x="35" y="485" font-size="12">One interface; no diffraction, bottom reflection or nonlinear dynamics. Long-wave validity is not certified.</text>','</svg>'])
    return '\n'.join(s)+'\n'

if __name__=='__main__':Path(__file__).with_name('water_caustic.svg').write_text(render())
