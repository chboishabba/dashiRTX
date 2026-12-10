"""Render the fold normal form and a conservative scalar flow witness."""
from pathlib import Path
from math import sqrt
import sys


def render():
    out=['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 800 620" font-family="sans-serif" font-size="14" fill="#182c39">','<rect width="800" height="620" fill="#f8fafc"/>']
    def text(x,y,t,size=14):out.append(f'<text x="{x}" y="{y}" font-size="{size}">{t}</text>')
    def line(x,y,X,Y,c='#557180',w=1):out.append(f'<path d="M{x:g} {y:g} L{X:g} {Y:g}" stroke="{c}" stroke-width="{w}" fill="none"/>')
    def rect(x,y,w,h,c):out.append(f'<rect x="{x:g}" y="{y:g}" width="{w:g}" height="{h:g}" fill="{c}"/>')
    text(30,36,'Two physical reasons to retain coarse-graining residuals',23)
    text(30,67,'1. Fold caustic: many source positions reach one detector region',17)
    text(30,91,'A normal-form map, not a full refracting surface. Each line carries equal source flux.')
    line(65,130,385,130);line(65,245,385,245)
    for j in range(-8,9):
        u=j/8;line(225+160*u,130,65+320*u*u,245,'#087c88' if j>=0 else '#c46a26',1.2)
    text(30,119,'Source');text(30,268,'Detector');text(66,289,'Fold at 0');text(380,268,'1')
    text(420,119,'Equal-width detector bins');text(420,140,'Integrated flux, not point intensity')
    for j in range(8):
        m=sqrt((j+1)/8)-sqrt(j/8);rect(425+43*j,246-250*m,33,250*m,'#087c88')
    line(420,246,770,246);text(420,269,'First bin receives 35.4% of all flux.');text(420,290,'No division by the zero Jacobian.')
    line(30,309,770,309,'#bac8ce');text(30,340,'2. Fluid: the same coarse mass does not determine the next step',17)
    text(30,365,'Two periodic six-cell states, grouped into blocks of three. Nonlinear outgoing flux = floor(u²/16).')
    for row,u in enumerate(([4,4,4,4,4,4],[0,4,8,4,4,4])):
        y=400+85*row;f=[x*x//16 for x in u];v=[u[i]+f[i-1]-f[i] for i in range(6)]
        text(30,y+17,'Uniform' if row==0 else 'Hidden variation')
        for j,x in enumerate(u):
            rect(180+j*53,y+26-3*x,40,3*x,'#087c88' if j<3 else '#71849a');text(194+j*53,y+45,str(x))
        line(335,y-2,335,y+49,'#182c39',2)
        text(520,y+14,f'Old block mass: {sum(u[:3])}, {sum(u[3:])}')
        text(520,y+38,f'New block mass: {sum(v[:3])}, {sum(v[3:])}')
    text(30,585,'Both conserve total mass 24. Keep boundary flux and hidden moments; averages alone fail.')
    out.append('</svg>');return '\n'.join(out)+'\n'


if __name__=='__main__':Path(sys.argv[1]).write_text(render())
