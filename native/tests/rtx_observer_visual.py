"""Visual explanation of the exact terminal observer and relighting witness."""
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path
W=np.array([[1,0,0,1],[0,1,0,1],[0,0,1,1]])
x=np.array([1,1,1,0]);y=np.array([0,0,0,1]);M=np.diag([1,0,0,0]);
fig,ax=plt.subplots(2,2,figsize=(11,7.5),layout='constrained')
fig.suptitle('Keep only the information the requested colour can distinguish\nSynthetic detector and uniform quantizer, not calibrated CIE colour',fontsize=15,weight='bold')
a,b,c,d=ax.ravel();p=np.arange(4);a.bar(p-.18,x,.36,label='Spectrum A');a.bar(p+.18,y,.36,label='Spectrum B');a.set(xticks=p,xticklabels=['Bin 1','Bin 2','Bin 3','Bin 4'],ylim=(0,1.2),ylabel='Energy (synthetic units)',title='1. Different physical spectra');a.legend()
p=np.arange(3);b.bar(p-.18,W@x,.36,label='A');b.bar(p+.18,W@y,.36,label='B');b.set(xticks=p,xticklabels=['R','G','B'],ylim=(0,1.2),title='2. Identical detector response');b.legend();b.text(.5,.13,'Both give (1, 1, 1)',transform=b.transAxes,ha='center',bbox=dict(facecolor='white',edgecolor='none'))
c.bar(p-.18,W@M@x,.36,label='A');c.bar(p+.18,W@M@y,.36,label='B');c.set(xticks=p,xticklabels=['R','G','B'],ylim=(0,1.2),title='3. A material separates the two spectra');c.legend();c.text(.5,.13,'A → (1, 0, 0); B → (0, 0, 0)',transform=c.transAxes,ha='center')
levels=8;xx=np.linspace(0,1,1000);d.step(xx,np.floor(xx*(levels-1)),where='post',label='Uniform floor quantizer (8 levels)');d.axvspan(.32,.38,color='#159a80',alpha=.25,label='Admitted: one code');d.axvspan(.40,.47,color='#df932f',alpha=.25,label='Unresolved: crosses boundary');d.set(xlim=(0,1),ylim=(-.2,7.2),xlabel='Linear detector value',ylabel='Output code',title='4. Stop refining when the code is fixed');d.legend(loc='upper left',fontsize=8)
for a in ax.ravel():a.grid(alpha=.15,axis='y')
fig.savefig(Path(__file__).with_suffix('.png'),dpi=150)
