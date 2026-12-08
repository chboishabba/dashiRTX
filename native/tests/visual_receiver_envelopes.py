"""Visualize the literal Q40 rounding control and revision guard."""
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
fig,ax=plt.subplots(1,2,figsize=(12,5.5),layout='constrained')
fig.suptitle('Refine geometry without forgetting valid numerical bounds',fontsize=18,fontweight='bold')
a,b=ax
for y,lo,hi,label,col in [(3,2,3,'Original bound','#276e64'),(2,0,9,'Nine rounded children','#be7b25'),(1,2,3,'Intersection','#276e64')]:
    a.plot([lo,hi],[y,y],lw=10,color=col,solid_capstyle='butt');a.scatter([lo,hi],[y,y],color=col,s=24,zorder=3);a.text(hi+.15,y,f'[{lo}, {hi}]',va='center',fontsize=11)
a.set(xlim=(-.5,10.5),ylim=(.2,3.8),yticks=[1,2,3],yticklabels=['Publish intersection','Refined raw sum','Original parent'],xlabel='Q40 integer units',title='1. Same physical scene: retain both bounds')
a.grid(axis='x',alpha=.2);a.spines[['top','right','left']].set_visible(False)
b.set(xlim=(0,10),ylim=(0,10),title='2. After an edit: old bound is not evidence');b.axis('off')
for x,y,w,h,col,label in [(1,7,8,1.6,'#e0f0e8','Source revision 0 · geometry revision 0'),(1,4.2,8,1.6,'#f7dfc1','Source revision 1 · geometry revision 0'),(1,1.3,8,1.6,'#e3e9f0','Use only current physical bounds')]:
    b.add_patch(Rectangle((x,y),w,h,facecolor=col,edgecolor='#667085',linewidth=1));b.text(x+w/2,y+h/2,label,ha='center',va='center',fontsize=11)
b.annotate('source changes',xy=(5,5.85),xytext=(5,6.8),ha='center',arrowprops={'arrowstyle':'->'})
b.annotate('revision mismatch: discard old constraint',xy=(5,2.95),xytext=(5,3.9),ha='center',fontsize=10,arrowprops={'arrowstyle':'->'})
fig.savefig(Path(__file__).with_name('receiver_envelopes.png'),dpi=150)
