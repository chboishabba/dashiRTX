from pathlib import Path
from rtx_quadratic_model import bounds, polynomial
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrowPatch
h=.004;R,q,u,b1,b2=bounds([h,h],[h,h],[10.,0.],10.,.001)
x=np.linspace(-1,1,1001);s=np.stack([x,np.zeros_like(x)],axis=1)*h/R;r=np.array([.6,-.5])*h/R;d=r-s;l=d@u;t=np.sqrt(1+2*l+(d*d).sum(axis=1));e=((d*d).sum(axis=1)-l*l)/(t+1+l);exact=(1/(q*t**3)-1j/t**2)*np.exp(1j*q*e);p=polynomial(q,u,s,r)
fig=plt.figure(figsize=(12,8),layout='constrained');gs=fig.add_gridspec(2,2);a=fig.add_subplot(gs[0,0]);b=fig.add_subplot(gs[0,1]);c=fig.add_subplot(gs[1,0]);dax=fig.add_subplot(gs[1,1]);fig.suptitle('Keep the physical wave; improve the regional approximation',fontsize=19,fontweight='bold')
a.set(xlim=(0,10),ylim=(0,5));a.axis('off');a.set_title('1  One source patch illuminates a receiver patch',loc='left',fontweight='bold');a.add_patch(Rectangle((.7,.7),2,.9,facecolor='#dceee9',edgecolor='#187d70'));a.add_patch(Rectangle((7,3.1),2,.9,facecolor='#e0e6f2',edgecolor='#415e9c'))
for i in np.linspace(.85,2.55,5):
 for j in np.linspace(7.15,8.85,4):a.plot([i,j],[1.6,3.1],color='#64748b',alpha=.14)
a.add_patch(FancyArrowPatch((1.7,1.6),(8,3.1),arrowstyle='-|>',mutation_scale=15,color='#187d70',lw=2));a.text(1.7,.45,'Source field',ha='center');a.text(8,4.2,'Receiver region',ha='center');a.text(5,1.8,'Shared centre direction',ha='center',rotation=13);a.text(5,.05,'Schematic; actual patch widths are 8 mm.',ha='center',fontsize=10)
b.set_title('2  Remove the fast phase, keep its curvature',loc='left',fontweight='bold');b.plot(x,q*e,label='Exact remaining phase',color='#415e9c');b.plot(x,q*((s-r)**2).sum(axis=1)/2-q*l*l/2,'--',label='Quadratic phase',color='#187d70');b.set(xlabel='Position across source patch',ylabel='Residual phase (rad)');b.legend(fontsize=9);b.grid(alpha=.2)
c.set_title('3  Compare errors against the same tolerance',loc='left',fontweight='bold');c.semilogy(x,abs(exact-complex(1/q,-1)),label='Rank one: pointwise error',color='#be6b29');c.semilogy(x,abs(exact-p),label='Six moments: pointwise error',color='#187d70');c.axhline(.001,color='#333',ls=':',label='Requested tolerance');c.axhline(b2,color='#187d70',ls='--',label='Six-moment whole-patch bound');c.set(xlabel='Position across source patch',ylabel='Normalized kernel error');c.legend(fontsize=8);c.grid(alpha=.2)
dax.set_title('4  Fewer geometric pair tests at equal tolerance',loc='left',fontweight='bold');widths=np.array([.5,1,2,4,8]);dax.plot(widths,[1,43,259,4147,227059],'o-',label='Rank one only',color='#be6b29');dax.plot(widths,[1,1,1,1,43],'o-',label='Rank one or six',color='#187d70');dax.set(yscale='log',xlabel='Region half-width (mm)',ylabel='Pair tests (log scale)');dax.legend(fontsize=9);dax.grid(alpha=.2);dax.text(.98,.03,'Model counts, not GPU timings.',transform=dax.transAxes,ha='right',fontsize=9)
fig.savefig(Path(__file__).with_suffix('.png'),dpi=150)
