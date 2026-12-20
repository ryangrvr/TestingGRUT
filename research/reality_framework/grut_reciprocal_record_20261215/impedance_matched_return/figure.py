"""Generate the comparison figure from the recorded numerical samples."""
import sys,json
from pathlib import Path
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.ticker import FuncFormatter,NullFormatter
root=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).parent
def read(k):return json.loads((root/(k+'.json')).read_text())
navy='#132e47';teal='#007670';red='#bb4728';blue='#31649e';grey='#546d7b';gr='#dce4e7'
mpl.rcParams.update({'font.size':10,'text.color':navy,'axes.titlecolor':navy,
                     'axes.labelcolor':navy,'ytick.color':grey,'xtick.color':grey,
                     'axes.spines.top':False,'axes.spines.right':False,
                     'axes.spines.left':False,'axes.spines.bottom':False,
                     'axes.titleweight':'bold','axes.titlepad':13,'font.family':'DejaVu Sans'})
fig,axes=plt.subplots(2,2,figsize=(13.9,8.7))
fig.subplots_adjust(left=.085,right=.97,bottom=.127,top=.833,hspace=.59,wspace=.25)
fig.text(.04,.946,'Can a signal survive a change of links?',weight='bold',size=22)
fig.text(.04,.902,'GRUT   /   Linear waves on grown networks     •     Error uses all measured vertices and all twelve readings.',size=12,color=grey)
a,b,c,d=axes.ravel()
def fmt(ax):
    ax.yaxis.set_major_formatter(FuncFormatter(lambda x,_:f'{x:g}%'))
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.set_axisbelow(True);ax.grid(axis='y',color=gr,linewidth=.8)
    ax.tick_params(axis='both',which='both',length=0,pad=5)
def threshold(ax):
    ax.axhline(10,linestyle=(0,(4,4)),color=grey,lw=1.1,zorder=1)
def key(ax,y=-.205,n=2):
    ax.legend(loc='upper left',bbox_to_anchor=(-.012,y),frameon=False,ncol=n,
              handlelength=1.7,fontsize=9.4,handletextpad=.5,columnspacing=1.4,borderaxespad=0)
A=read('results');B=read('standby');stream=np.arange(150,154)
a.set_title('A    Same impulse on the original networks',loc='left',size=13)
for dx,name,y,color,symbol in [
    (-.13,'Original return',[q['arms']['native']['error'] for q in A],red,'o'),
    (.13,'Shared shunt',[q['arms']['wire']['error'] for q in A],blue,'s'),
    (0,'Prepared fast line',[q['results']['main256']['error'] for q in B],teal,'D')]:
    a.scatter(stream+dx,np.array(y)*100,color=color,s=45,label=name,marker=symbol,zorder=3)
a.set_yscale('log');a.set_ylim(.28,140);a.set_yticks([.5,1,3,10,30,100]);a.set_xticks(stream)
a.set_xlim(149.53,153.47);fmt(a);threshold(a);key(a,-.158,3)
b.set_title('B    Vertex drive with the line speed limited',loc='left',size=13)
band=read('band');ids=[q['index'] for q in band]
b.axvspan(157.5,161.5,color='#e6f3f1',zorder=-2)
b.text(159.5,58,'New histories',color=teal,ha='center',size=9.2)
for k,label,color,marker in [('short','One unit',red,'o'),('primary','Five units',teal,'D'),('change','Switching alone',blue,'s')]:
    y=[100*(v[k]['fine']['error'] if k!='change' else v['relative_to_static']) for v in band]
    b.scatter(ids,y,s=32,color=color,label=label,marker=marker,zorder=3)
b.set_yscale('log');b.set_xlim(149.5,161.5);b.set_ylim(.25,90)
b.set_yticks([.5,1,3,10,30]);b.set_xticks(ids);b.tick_params(axis='x',labelsize=9);fmt(b);threshold(b);key(b,-.158,3)
c.set_title('C    When did the last bond return?',loc='left',size=13)
times=[r['windows'][1][0] for r in read('chronology')]+[r['mechanics']['windows'][1][0] for r in read('band_inputs')]
deadline=1050+12*np.sqrt(486)
c.axhspan(deadline,1328,color='#fff1e9');c.axhline(deadline,color=red,lw=1.2,ls='--')
c.text(157.5,deadline+2.25,'Reading 12',ha='center',color=red,fontsize=9)
x=np.arange(154,162)
c.scatter(x,times,s=47,c=[teal if t<=deadline else red for t in times],zorder=3)
c.set_xticks(x);c.set_xlim(153.5,161.5);c.set_yticks(np.arange(1270,1321,10))
c.set_ylim(1268,1326);c.set_ylabel('Service time');c.grid(axis='y',color=gr);c.tick_params(length=0,pad=5)
c.set_xlabel('Network history',labelpad=9)
d.set_title('D    Energy exported across depth 12',loc='left',size=13)
v=read('cooling')[:24];t=np.arange(8,225,8)
for tag,label,col in [('low','In band',teal),('high','Above band',red)]:
    y=np.array([[100*s['export'] for s in u['rows']] for u in v if u['band']==tag])
    d.fill_between(t,np.min(y,axis=0),np.max(y,axis=0),color=col,alpha=.17,lw=0)
    d.plot(t,np.median(y,axis=0),lw=2.2,color=col,label=label)
d.set_yscale('log');d.set_ylim(.0005,11);d.set_xticks([8,56,112,168,224])
d.set_yticks([.001,.01,.1,1,10]);d.set_xlim(8,224);fmt(d);key(d,-.15,2)
d.text(.99,-.195,'Service time',transform=d.transAxes,ha='right',va='center',fontsize=10)
fig.text(.04,.022,'Dashed lines in A and B mark the 10% wave criterion.  D shows the median and range across 12 trials per frequency in a separate thermal control.',color=grey,fontsize=10)
fig.savefig(root/'result.png',dpi=155,facecolor='white')
# A profile example and the entire equal-energy comparison.
from reaction import experiment
fig,(a,b)=plt.subplots(1,2,figsize=(13.6,5.4),gridspec_kw={'width_ratios':[1.21,1]})
fig.subplots_adjust(left=.083,right=.969,top=.742,bottom=.252,wspace=.29)
fig.text(.04,.9,'How an internal wave can delay a mechanical gate',weight='bold',size=20)
fig.text(.04,.83,'One isolated pilot    •    Energy flows in both directions. The shaded interval is the opening of the upper gate.',size=11.5,color=grey)
for ax in [a,b]:
    ax.axvspan(35/36,37/36,color='#dcefe8',zorder=-2)
    ax.axvline(1,lw=1,color=teal,ls='--',zorder=0)
    ax.set_axisbelow(True);ax.grid(axis='y',color=gr);ax.tick_params(length=0,pad=5)
    ax.set_xlabel('Elapsed time in empty-track periods',labelpad=10)
a.set_title('A    The same track under three loads',loc='left',size=12.5)
for mode,energy,color,lab in [('ends',1/64,teal,'Linear, 1/64'),('inside',1/64,red,'Internal, 1/64'),('inside',1/16,blue,'Internal, 1/16')]:
    trace=[];experiment((5,9,mode,energy),trace)
    t,z=zip(*trace)
    a.plot(t,z,color=color,lw=2.2,label=lab);a.scatter([t[-1]],[1],s=30,color=color,zorder=4)
a.set_xlim(0,1.18);a.set_ylim(-.035,1.05);a.set_ylabel('Bond occupation',labelpad=8)
a.set_xticks([0,.2,.4,.6,.8,1,1.15]);a.set_xticklabels(['0','0.2','0.4','0.6','0.8','1','1.15'])
key(a,-.244,3)
b.set_title('B    Same energy of 1/64 on every track',loc='left',size=12.5)
r=read('reaction');rows=[v for v in r if v['energy']==1/64]
for j in range(0,16,2):
    e,h=rows[j:j+2];assert e['mode']=='ends' and h['mode']=='inside'
    b.plot([e['periods'],h['periods']],[7-j//2]*2,c='#b5c3cb',lw=1.3)
for mode,color,label in [('ends',teal,'Linear profile'),('inside',red,'Internal mode')]:
    b.scatter([v['periods'] for v in rows if v['mode']==mode],np.arange(7,-1,-1),label=label,color=color,s=42,zorder=4)
b.set_yticks(np.arange(7,-1,-1),[f"a = {v['a']},  l = {v['length']}" for v in rows[::2]])
b.set_xlim(.967,1.122);b.set_ylim(-.5,7.5);b.set_xticks([.98,1,1.02,1.04,1.06,1.08,1.10,1.12])
b.set_xticklabels(['0.98','1','1.02','1.04','1.06','1.08','1.10','1.12'])
b.tick_params(axis='both',labelsize=9)
key(b,-.244,2)
fig.text(.04,.024,'A uses ramp setting a = 5 and a nine-leg bypass. At the larger internal load the pilot turns before the bond reaches zero occupation.',color=grey,fontsize=10)
fig.savefig(root/'gate.png',dpi=150,facecolor='white')
