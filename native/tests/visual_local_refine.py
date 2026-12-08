"""Visual proof of local joint refinement; actual finite resident model."""
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np
ns={'__file__':__file__};exec(Path(__file__).with_name('model_local_refine.py').read_text().split('\nstats=defaultdict(int)')[0],ns)
# One receiver row, nine by nine source. Product image projects all 81 texels to columns.
R=ns['Resident']; S=ns['S']; bad=ns['bad']; refine=ns['refine']; points=ns['points']
a=R((0,0,7,0),[[0]*9 for _ in range(9)],(-3,-3),20,[],S//1000,1)
# First acquire a mixed retained cut: only one coarse source location is changed.
a.edit_source(0,0,255);refine(a,28)
a.edit_source(8,8,255)
before=[tuple(v) for v in a.pairs];dirty={i for i in range(len(before)) if bad(a,i)}
tests,splits=refine(a,20);after=[tuple(v) for v in a.pairs]
# one pixel per product coordinate, each leaf a unique index. Show parent identity by color category.
def image(rows,old=False):
    m=np.zeros((8,81),int)
    for i,(p,c,k,v) in enumerate(rows):
        x,y,s=c
        typ=(1 if i in dirty else 0) if old else (2 if i>=len(before) or (i<len(before) and rows[i]!=before[i]) else (1 if i in dirty else 0))
        for px,py in points(p):
            for yy in range(y,y+s):
                for xx in range(x,x+s):m[px,yy*9+xx]=typ
    return m
from matplotlib.colors import ListedColormap
fig,axs=plt.subplots(2,1,figsize=(12,6.8),layout='constrained');fig.suptitle('Local refinement: preserve the physical cut, reopen only unresolved pairs',fontsize=16,fontweight='bold')
for ax,m,title in zip(axs,[image(before,True),image(after)],[f'1. After a source edit: {len(dirty)} of {len(before)} retained interactions exceed their local budget',f'2. After local refinement: {splits} splits, {tests} new geometry tests; unchanged pairs stay retained']):
    ax.imshow(m,aspect='auto',cmap=ListedColormap(['#cbd5e1','#e5a348','#21867a']),vmin=0,vmax=2,interpolation='nearest');ax.set(title=title,ylabel='Receiver positions',xlabel='Source texel index (9 rows of 9)');ax.set_xticks([0,8,17,26,35,44,53,62,71,80]);ax.set_yticks(range(8));
    for x in range(8,80,9):ax.axvline(x+.5,color='white',lw=.65,alpha=.7)
from matplotlib.patches import Patch
axs[1].legend(handles=[Patch(color=c,label=l) for c,l in zip(['#cbd5e1','#e5a348','#21867a'],['Preserved','Previously unresolved, not replaced','New child interactions'])],loc='upper center',bbox_to_anchor=(.5,-.22),ncol=3,frameon=False)
fig.savefig(Path(__file__).with_name('local_refine_visual.png'),dpi=150)
print('before',len(before),'dirty',len(dirty),'after',len(after),'tests',tests,'splits',splits)
