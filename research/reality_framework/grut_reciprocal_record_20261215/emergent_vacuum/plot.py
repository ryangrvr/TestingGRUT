"""Manuscript figure from archived measurements, without rerunning simulations."""
from pathlib import Path
import numpy as np
import json,sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
ROOT=Path(__file__).resolve().parent
def data(name):
    return json.loads((ROOT/(name+'.json')).read_text())
navy='#172d43';teal='#00736d';rust='#bc4b28';gray='#536579';grid='#d5dfe5';violet='#6252aa'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'text.color':navy,
                     'axes.labelcolor':gray,'xtick.color':gray,'ytick.color':gray})
fig,ax=plt.subplots(2,2,figsize=(12.8,8.8))
fig.subplots_adjust(left=.083,right=.96,top=.83,bottom=.103,hspace=.63,wspace=.29)
fig.text(.052,.95,'GRUT    /    VACUUM RESPONSE ON GROWN NETWORKS',color=teal,fontsize=10,weight='bold')
fig.text(.052,.895,'Where the ordered prediction works',fontsize=22,weight='bold')
a,b,c,d=ax.ravel()
for x,title in zip((a,b,c,d),('A    Spectral weight on the open sample','B    Signal from carrier motion at the center',
                                'C    Success by depth inside the network','D    Coverage across the whole sample')):
    x.set_title(title,loc='left',fontsize=12,pad=14,fontweight='bold')
    x.spines[['right','left','top']].set_visible(False)
    x.spines['bottom'].set_color(grid);x.set_axisbelow(True);x.grid(axis='y',color=grid,lw=.6)
    x.tick_params(which='both',length=0,pad=5)
for x in (a,c,d):x.yaxis.set_major_formatter(PercentFormatter(1,0))
sc=data('scan')['32768']
for rows,col,label in [(sc['raw'],rust,'Original'),(data('ballot_scan')['32768'],teal,'New ballot'),
                       (sc['cube'],gray,'Open cube')]:
    w=[min(z['mass10'] for z in rows['rows'] if z['m']==i) for i in range(1,11)]
    a.plot(np.arange(1,11)*np.pi/32,w,'o-',color=col,ms=4,lw=2,label=label)
a.axhline(.8,lw=1,color=gray,ls='--');a.set(xlim=(.05,1.02),ylim=(0,1.04),xlabel='Wave number k   ·   32,768 sites',ylabel='Within 10% of median')
a.legend(frameon=False,fontsize=9,ncol=3,loc='upper left',handlelength=1.55,columnspacing=1.2)
r=data('local')['trials'][0]
for k,axis,col,style,label in [('expected','y',navy,'-','Ordered prediction'),
                                ('measured','y',teal,'o','Radial reading'),
                                ('measured','z',rust,'x','Orthogonal reading')]:
    z=r[k];v=(np.array(z[axis+'1']['trace'])-z[axis+'0']['trace'])*1e6
    b.plot(np.arange(1,13),v,style,color=col,lw=2,ms=6,mfc='white',mew=1.6,label=label)
b.set(xlim=(.6,12.5),ylim=(-119,190),xticks=[1,3,6,9,12],xlabel='Observation time   ·   first reserved chart',ylabel='Mobile minus fixed  (×10⁻⁶)')
b.axvline(6.5,ls=':',lw=1,color=gray)
b.legend(frameon=False,fontsize=9,loc='lower left',handlelength=1.5)
series=data('depth')
points=[s['measurement'] for s in series]
for k,col,label in [('wave',teal,'Waveform'),('both',violet,'Both tests')]:
    u=[]
    for i in range(29):
        rows=[r['by_depth'][str(i)] for r in points if str(i) in r['by_depth']]
        u.append(sum(z[k] for z in rows)/sum(z['total'] for z in rows))
    c.plot(np.arange(len(u)),u,'o-',ms=3.8,lw=2,color=col,label=label)
for i in (12,21):c.axvline(i,color=gray,lw=1,ls='--',zorder=0)
c.set(xlim=(-.5,28.5),ylim=(-.035,1.05),xticks=[0,4,8,12,16,21,25,28],
      xlabel='Hops to nearest site with fewer than six neighbors',ylabel='Passing sites at that depth')
c.legend(frameon=False,fontsize=9,loc='upper left')
sizes=[32768,65536,131072]
for k,dx,col,label in [('wave',-.17,teal,'Waveform'),('both',.17,violet,'Both tests')]:
    vals=[]
    for n in sizes:
        z=[r['measurement'] for r in series if r['n']==n]
        vals.append(sum(row[k] for row in z)/sum(row['total'] for row in z))
    bars=d.bar(np.arange(3)+dx,vals,width=.31,color=col,label=label)
    d.bar_label(bars,labels=['%.1f%%'%(100*j) for j in vals],fontsize=9,padding=5)
d.set(ylim=(0,.59),xticks=range(3),xticklabels=[f'{n:,}' for n in sizes],
      xlabel='Sites per chart   ·   two new histories per size',ylabel='All antinodes passing')
d.legend(frameon=False,fontsize=9,loc='upper left',handlelength=1.4)
fig.text(.06,.02,'A shows the weaker polarization. B uses a different, local detector. C and D include missing detectors in the denominator.',color=gray,fontsize=9.5)
fig.savefig(sys.argv[1],dpi=160)
