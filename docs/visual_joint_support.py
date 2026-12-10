"""Regenerate the visual support-exclusion example. Usage: python visual_joint_support.py [output.png]."""
import sys
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Patch
from matplotlib.colors import ListedColormap
p=np.arange(-4,5,2); s=p.copy(); old=(-3,-1); new=(1,3)
def hit(x,y,b): return x+y+1>=2*b[0] and x+y-1<=2*b[1]
M=np.array([[int(hit(x,y,old))+2*int(hit(x,y,new)) for y in s] for x in p])
fig=plt.figure(figsize=(12,6.8),layout='constrained'); gs=fig.add_gridspec(2,2,height_ratios=[4,1.1]); ax=fig.add_subplot(gs[0,0]); bx=fig.add_subplot(gs[0,1]); cx=fig.add_subplot(gs[1,:])
fig.suptitle('Visual proof: moving a blocker must reopen old AND new support',fontsize=18,fontweight='bold')
for x in p:
 for y in s:
  if hit(x,y,old) or hit(x,y,new): ax.plot([x,y],[0,2],color='#8b97a3',alpha=.24,lw=1)
ax.plot(p,[0]*len(p),'o',color='#1b4965'); ax.plot(s,[2]*len(s),'s',color='#1b4965')
for x in s: ax.plot([x-1,x+1],[2,2],color='#1b4965',lw=3,alpha=.4)
ax.plot(old,[1,1],lw=10,color='#d97706',solid_capstyle='butt',label='Old blocker');ax.plot(new,[1,1],lw=10,color='#147d92',solid_capstyle='butt',label='New blocker');ax.annotate('move',xy=(1,1.15),xytext=(-1,1.15),arrowprops=dict(arrowstyle='->',lw=1.5),ha='center')
ax.set(xlim=(-5.5,5.5),ylim=(-.35,2.35),xlabel='Horizontal position',yticks=[0,1,2],yticklabels=['Receiver plane','Blocker plane','Source plane'],title='1. Every path crosses the middle plane');ax.legend(loc='upper left',fontsize=9);ax.spines[['top','right']].set_visible(False)
colors=['#e5e7eb','#f4b76b','#79c4d0','#a899cc'];bx.imshow(M,cmap=ListedColormap(colors),vmin=0,vmax=3);bx.set(xticks=range(5),xticklabels=s,yticks=range(5),yticklabels=p,xlabel='Source cell centre',ylabel='Receiver position',title='2. Recheck the union of both footprints')
for i in range(5):
 for j in range(5):bx.text(j,i,['keep','old','new','both'][M[i,j]],ha='center',va='center',fontsize=10,color='#172533')
bx.legend(handles=[Patch(color=c,label=l) for c,l in zip(colors,['Unchanged','Old support','New support','Both'])],loc='upper center',bbox_to_anchor=(.5,-.15),ncol=2,fontsize=9,frameon=False)
cx.axis('off');cx.text(.01,.94,'3. Why this is safe',fontweight='bold',fontsize=13,va='top');cx.text(.01,.65,'If a pair misses both footprints, changing this blocker cannot alter any ray in the pair.\nA pair that was dark can become visible: keep its address even when its contribution is zero.\nThis diagram is a 1-D slice of the exact rectangular footprint test; it is not a rendered image.',fontsize=11,va='top',linespacing=1.55)
fig.savefig(sys.argv[1] if len(sys.argv)>1 else 'joint_frontier_visual.png',dpi=150)
print(M, 'union', np.count_nonzero(M))
