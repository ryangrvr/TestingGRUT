"""Full-support windows and the comparison during withdrawal."""
from pathlib import Path
import json,sys
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
root=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).parent
def load(s):return json.loads((root/(s+'.json')).read_text())
a=load('phase_run');z=load('crossing');r=load('retime')
ink='#17314c';teal='#007b71';orange='#bc5028';blue='#36749e';gray='#657585'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'axes.edgecolor':'#cad3dc','axes.labelcolor':ink,
     'text.color':ink,'xtick.color':ink,'ytick.color':ink,'axes.spines.top':False,'axes.spines.right':False,
     'legend.frameon':False,'axes.titleweight':'bold','axes.titlepad':13})
fig=plt.figure(figsize=(12.8,8))
M=fig.add_gridspec(2,2,height_ratios=[.83,1.18],hspace=.52,wspace=.32,
        left=.08,right=.963,top=.82,bottom=.1)
fig.text(.06,.943,'The links return. The pulse has changed.',fontsize=23,fontweight='bold')
fig.text(.06,.895,'Four new histories with independently phased mechanical gates   /   GRUT   •   20 December 2026',color=gray,fontsize=12)
ax=fig.add_subplot(M[0,:]);ax.set_title('Intervals with every repair link fully occupied',loc='left')
for j,d in enumerate(a):
    ax.broken_barh([(i,u-i) for i,u in d['runs'][0]['windows']],(3-j-.27,.54),facecolor=teal)
for start,col,txt in [(600,blue,'First test'),(1050,orange,'Crossing'),(1450,blue,'Second test')]:
    ax.axvspan(start,start+265,alpha=.13,color=col,lw=0)
    ax.text(start+132,3.56,txt,color=col,ha='center',size=10,weight='bold')
ax.set_xlim(0,2300);ax.set_ylim(-.6,4.2);ax.set_yticks(range(4),[153,152,151,150]);ax.set_xticks([0,300,600,900,1200,1500,1800,2100,2300]);ax.set_ylabel('Stream');ax.set_xlabel('Service time')
b=fig.add_subplot(M[1,0]);b.set_title('A pulse launched at time 1,050',loc='left')
t=1050+np.arange(1,13)*27/np.sqrt(1.5)
E=100*np.array([i['scores'][-1]['times'] for i in z])
b.fill_between(t,E.min(axis=0),E.max(axis=0),color='#edb99d',alpha=.85)
b.plot(t,E.mean(axis=0),color=orange,marker='o',ms=4,lw=2)
b.axvline(1125,color=gray,ls='--',lw=1);b.text(1120,94,'First exit',ha='right',va='top',size=9)
b.axhline(10,color=ink,ls=':',lw=1);b.text(1309,13,'10% threshold',size=9,ha='right')
b.set_xlim(1050,1325);b.set_ylim(0,max(105,np.max(E)+5));b.set_xlabel('Service time');b.set_ylabel('Wave error at each reading (%)')
c=fig.add_subplot(M[1,1]);c.set_title('Final spatial error after reassembly',loc='left')
j=np.arange(4)
c.bar(j-.185,[100*i['original_gauge'] for i in r],width=.36,color=orange,label='Gauge prediction')
c.bar(j+.185,[100*i['residual'] for i in r],width=.36,color=blue,label='Best time and amplitude fit')
c.set_xticks(j,[150,151,152,153]);c.set_ylim(0,110);c.set_ylabel('Relative error (%)');c.set_xlabel('Stream');c.legend(ncol=2,loc='upper center',fontsize=9,columnspacing=1,handlelength=1.4)
for ax in (ax,b,c):
    ax.set_axisbelow(True);ax.grid(axis='x' if ax is fig.axes[0] else 'y',color='#e2e8ec',linewidth=.8)
    ax.tick_params(length=0,pad=5)
fig.savefig(root/'return_result.png',dpi=155,metadata={'Software':'Matplotlib'})
