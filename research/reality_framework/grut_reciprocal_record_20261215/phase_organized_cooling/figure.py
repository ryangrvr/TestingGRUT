"""Regenerate the two figures from the scored files."""
from pathlib import Path
import sys,json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import PercentFormatter
w=Path(sys.argv[1]).resolve()
ink,sea,orange,grey,blue='#163145','#08776E','#B44924','#526A78','#3656A0'
plt.rcParams.update({'font.family':'DejaVu Sans','text.color':ink,'axes.labelcolor':ink,
    'xtick.color':grey,'ytick.color':grey,'axes.spines.top':False,'axes.spines.right':False,
    'axes.spines.left':False,'axes.edgecolor':'#C7D5DB','ytick.major.size':0,
    'axes.axisbelow':True,'axes.titleweight':'bold','axes.titlelocation':'left','font.size':10})
def layout(title,note):
    fig,ax=plt.subplots(1,2,figsize=(11,4.5))
    fig.subplots_adjust(left=.072,right=.98,bottom=.22,top=.755,wspace=.29)
    fig.text(.045,.90,title,size=17,weight='bold')
    fig.text(.045,.042,note,color=grey,size=9.5)
    for a in ax:
        a.grid(axis='y',color='#DFE7EA')
        a.yaxis.set_major_formatter(PercentFormatter(100,decimals=0))
    return fig,ax[0],ax[1]
def legend(a,**kw):a.legend(frameon=False,handlelength=2,fontsize=9,**kw)
def save(f,name):f.savefig(w/name,dpi=155,facecolor='white');plt.close(f)
r=json.loads((w/'scores.json').read_text())
fig,a,b=layout('Renewal survives while the distant pulse changes',
    'Each chart has 65,536 sites. The late pulse at 864 misses the ramps. An additional launch at 849 overlaps them.')
a.set_title('Energy beyond each depth on chart 169',pad=10)
a.set_ylim(0,103);a.set_xlim(0,900);a.set_xticks([0,225,450,675,900])
heat=np.array(r[0]['reduced'][-1]['history'])
for j,col,name in [(1,sea,'Outside depth 21'),(2,blue,'Outside depth 12')]:
    a.plot(heat[:,0],100*heat[:,j]/r[0]['chart']['initial'],color=col,lw=2.5,label=name)
a.axhline(50,color=grey,ls=':',lw=1.2);legend(a,loc='lower right');a.set_xlabel('Time after one energy deposit')
b.set_title('Change from the cold pulse, four hops out',pad=10)
b.set_ylim(0,.26);b.set_yticks([0,.05,.10,.15,.20,.25]);b.yaxis.set_major_formatter(PercentFormatter(100,2))
for i,(name,j) in enumerate([('169',sea),('162',blue)]):
    h=r[i];d=h['refinement']
    data=[d['first'][-1]['far'],d['active'][-1]['far'],h['windows']['lastover'][-1]['far']]
    b.bar(np.arange(3)+(i-.5)*.34,np.array(data)*100,width=.31,color=j,label='Chart '+name)
    b.scatter(1+(i-.5)*.34,d['active'][1]['heat128_far']*100,s=45,marker='D',c=orange,edgecolors='w',zorder=5,
              label='Finer heat history' if not i else None)
b.axhline(.1,color=orange,ls='--',lw=1.4)
b.text(2,.108,'0.10% target',color=orange,fontsize=9,ha='center')
b.set_xticks([0,1,2],['0','849','864']);b.set_xlabel('Pulse launch time')
legend(b,loc='upper right')
save(fig,'service.png')
fig,a,b=layout('The same flat cut allows different first-pole shares',
   'Both examples match the certified zero-midpoint absorptive terms. The finite-curvature towers are constructed examples.')
a.set_title('First pole as a fraction of the response',pad=10)
b.set_title('Positive-lag kernel relative to the flat limit',pad=10)
a.set_xlim(0,5);a.set_ylim(0,103);a.set_xlabel(r'Dimensionless lag $H\Delta$')
a.axvline(1,color=grey,ls=':');b.axhline(100,color=grey,ls=':')
b.set_xscale('log',base=2);b.set_xlim(1,1024);b.set_xticks([1,4,16,64,256,1024],['1','4','16','64','256','1024'])
b.set_xlabel(r'Inverse curvature scale $1/H$ at fixed lag 1')
models=json.loads((w/'cut.json').read_text())['models']
for model,col in zip(models,[sea,orange]):
    n=np.arange(1,2601,dtype=float);x=np.linspace(.04,5,400)
    a0=n**4-104*n**2/9+127/3-1280/(9*n**2);a0[:2]+=model['corrections']
    f=100*a0[0]/(a0@np.exp(-np.outer(n-1,x)))
    name='q = '+str(model['q'])
    a.plot(x,f,lw=2.5,label=name,color=col);v=model['shares']['at1']*100
    a.scatter(1,v,color=col,zorder=3);a.text(1.13,v-5,f'{v:.1f}%',color=col,fontsize=10)
    h=model['convergence'];b.plot([1/k['H'] for k in h],[100*k['lag_ratio'] for k in h],color=col,
        ls='-' if col==sea else '--',marker='o',fillstyle='none',lw=2,label=name)
legend(a,loc='lower right');legend(b,loc='upper right');save(fig,'cut.png')
