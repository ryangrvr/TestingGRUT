"""Finite calculations in the report. Run with a path to the result folder."""
from pathlib import Path
import json,sys
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
root=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).parent
def data(name):return json.loads((root/(name+'.json')).read_text())
ink='#172f45';blue='#2b6389';copper='#bb502e';mint='#007b72';gray='#677886'
plt.rcParams.update({'font.size':11,'font.family':'DejaVu Sans','text.color':ink,
    'axes.labelcolor':ink,'axes.edgecolor':'#b9c7cf','xtick.color':ink,'ytick.color':ink,
    'axes.spines.top':False,'axes.spines.right':False,'legend.frameon':False})
fig,axs=plt.subplots(2,2,figsize=(13,8.6))
fig.subplots_adjust(left=.082,bottom=.095,right=.965,top=.845,hspace=.55,wspace=.27)
fig.text(.06,.946,'What keeps a repaired interior coherent?',size=22,weight='bold')
fig.text(.06,.903,'GRUT  /  Finite network experiments    •    20 December 2026',size=12,color=gray)
for a,title in zip(axs.flat,['A   Depth after repair, stream 138','B   Carrier motion with energy stored',
    'C   Wave error on four fresh histories','D   Magnetic pulse inside the core, stream 140']):
    a.set_title(title,loc='left',fontsize=13,fontweight='bold',pad=13)
    a.grid(axis='y',color='#dde7ed',linewidth=.8);a.set_axisbelow(True);a.tick_params(length=0,pad=6)
a=axs[0,0];l=data('ledger')[2];s={d['assembly_released']:d['topology'] for d in data('heating') if d['index']==138 and d['substeps']==64}
vals=[u['max_depth'] for u in (l['raw'],l['route']['final'],s[1],s[0],l['full'])]
a.bar(range(5),vals,color=[gray,gray,copper,blue,mint],width=.64)
a.set_xticks(range(5),['Raw','Move\nlinks','Release\nall heat','Release\nrepair heat','Store\nall heat'])
a.set_ylabel('Maximum depth in hops');a.set_ylim(0,37)
a.axhline(21,color=ink,lw=1.1,ls='--');a.text(-.34,22.5,'Core threshold',size=10)
for i,v in enumerate(vals):a.text(i,v+.7,str(v),ha='center',weight='bold')
a=axs[0,1]
for d,c in zip(data('stored'),[copper,blue]):
    y=[100*r['corrected'] for r in d['4']['transfer']]
    a.plot([32,320],y,color=c,marker='o',lw=2,label=f"{d['index']}  /  {(32768 if d['index']==136 else 65536):,.0f} sites")
    for t,v in zip([32,320],y):a.text(t+10 if t==320 else t-10,v,f'{v:.1f}%',ha='left' if t==320 else 'right',va='center',color=c,weight='bold')
a.set_xticks([32,320]);a.set_xlim(-35,400);a.set_ylim(0,99);a.set_ylabel('Relative wave error (%)');a.set_xlabel('Time of pulse launch')
a.axhline(10,color=ink,lw=1,ls='--');a.legend(loc='upper left',fontsize=10)
a=axs[1,0];d=data('symmetry')
for j,name,c,label in [(0,'previous',gray,'Prior coefficient'),(1,'error',mint,'Symmetric prediction')]:
    y=[100*z['wave'][name] for z in d]
    a.scatter(range(4),y,s=59,marker=['s','o'][j],c=c,label=label,zorder=5)
a.set_yscale('log');a.set_xticks(range(4),['142','143','144','145']);a.set_xlim(-.4,3.4);a.set_ylim(2.e-6,100)
a.axhline(10,color=ink,lw=1,ls='--');a.legend(loc='lower left',fontsize=9)
a.set_ylabel('Relative wave error (%)');a.set_xlabel('Growth stream')
a=axs[1,1];v=data('window')[0]['channels']['y1'];t=np.arange(49)/4
a.plot(t,v['ordered']['trace'],color=copper,ls='--',lw=1.7,label='Axial plane wave')
a.plot(t,v['matched']['trace'],color=mint,lw=2.3,label='Same pulse on ordered lattice')
a.plot(t[::2],v['observed'][::2],ls='none',marker='o',mfc='white',ms=4.5,mec=ink,label='Grown interior')
a.set_xlim(0,12);a.set_ylim(-1.05,1.14);a.set_xlabel('Time after launch');a.set_ylabel('Normalized electric response')
a.legend(fontsize=9,loc='lower right',bbox_to_anchor=(1.01,.01))
fig.savefig(root/'result.png',dpi=155,metadata={'Software':'Matplotlib'})
