"""Plot saved comparisons. No rerun or parameter selection."""
from pathlib import Path
import sys, json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
w=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent
read=lambda name:json.loads((w/(name+'.json')).read_text())
blue='#006d70';red='#b74426';gray='#546779';ink='#132f44';light='#dbe5eb'
plt.rcParams.update({'font.size':10,'text.color':ink,'axes.labelcolor':ink,
 'xtick.color':gray,'ytick.color':gray,'font.family':'DejaVu Sans',
 'axes.spines.top':False,'axes.spines.left':False,'axes.spines.right':False,
 'axes.edgecolor':light,'xtick.major.size':0,'ytick.major.size':0})
f,(a,b)=plt.subplots(1,2,figsize=(12.6,5.8))
f.subplots_adjust(left=.074,right=.975,wspace=.24,top=.694,bottom=.22)
f.text(.033,.93,'GRUT    /    COLLECTIVE BACKREACTION',fontsize=10,weight='bold',color=blue)
f.text(.033,.85,'Where the energy sits changes what the network does',size=19,weight='bold')
f.text(.033,.78,'One overloaded link',size=14,weight='bold')
f.text(.54,.78,'Energy leaving the inner region',size=14,weight='bold')
f.text(.033,.73,'Pulse change relative to the clean history, 12 readings',color=gray)
f.text(.54,.73,'Net export by time 224 as a share of the initial deposit',color=gray)
for ax in (a,b):
 ax.set_axisbelow(True);ax.grid(axis='y',color=light,lw=.85);ax.tick_params(pad=8)
a.set_yscale('log');a.set_ylim(.0015,650);a.set_xlim(-.45,3.45)
a.set_yticks([.01,.1,1,10,100]);a.yaxis.set_major_formatter(FuncFormatter(lambda y,_:f'{y:g}%'))
a.minorticks_off();a.axhline(1,ls='--',lw=1,color=gray)
data=read('distant')
for j,z in enumerate(data):
 x=z['rows'][-1];lo=x['far']['disturbance']*100;hi=x['whole']['disturbance']*100
 a.plot([j,j],[lo,hi],lw=2,color='#bccbd6',zorder=2)
 a.scatter(j,lo,s=59,color=blue,zorder=4)
 a.scatter(j,hi,s=57,marker='D',ec=red,fc='white' if j==0 else red,zorder=4)
 a.annotate(f'{hi:.2f}%' if j else '202%*',(j,hi),xytext=(0,9),textcoords='offset points',ha='center',color=red,fontsize=9)
 a.annotate(f'{lo:.3f}%',(j,lo),xytext=(0,-16),textcoords='offset points',ha='center',color=blue,fontsize=9)
a.set_xticks(range(4),[str(z['index']) for z in data])
a.scatter([],[],s=42,color=red,marker='D',label='All sites')
a.scatter([],[],s=44,color=blue,label='At least four hops away')
a.legend(loc='upper center',bbox_to_anchor=(.49,-.125),ncol=2,frameon=False,handletextpad=.3)
g=read('emission')
for j,aligned in enumerate((False,True)):
 keys=['low','moment']
 v=np.array([[x['export']*100 for x in g if x['aligned']==aligned and x['band']==k and x['order']==44] for k in keys])
 x=np.array([j*2.8,j*2.8+1])
 for k,line in enumerate(v.T):
    b.plot(x,line,color=blue if not aligned else red,alpha=.44,lw=1.2,marker='o',markersize=3.8)
 b.plot(x,np.median(v,axis=1),lw=3,color=blue if not aligned else red,marker='o',markersize=6)
 b.text(np.mean(x),48,'Random signs' if not aligned else 'Aligned signs',ha='center',color=blue if not aligned else red,weight='bold')
b.set_ylim(0,52);b.set_xlim(-.58,4.38);b.set_xticks([0,1,2.8,3.8],['1.59','7.25','1.59','7.25'])
b.set_yticks([0,10,20,30,40]);b.yaxis.set_major_formatter(FuncFormatter(lambda y,_:f'{y:g}%'))
b.set_xlabel('Emitter frequency squared in model units',labelpad=13)
f.text(.033,.04,'* Stream 166 failed the all-site refinement test. Its distant result passed.',color=gray,size=9)
f.text(.54,.04,'Thin lines pair the 12 matched runs. Thick lines connect medians.',color=gray,size=9)
f.savefig(w/'result.png',dpi=165,facecolor='white')
