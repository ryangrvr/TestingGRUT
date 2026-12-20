"""Recreate the manuscript figure from the saved graph scores."""
from pathlib import Path
import json,sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
from prediction import poles
HERE=Path(__file__).resolve().parent
def load(name):return json.loads((HERE/(name+".json")).read_text())
ink="#183438";sea="#086D69";rust="#B04A25";line="#D2DCDB";gray="#4B6265"
plt.rcParams.update({"font.size":10,"font.family":"DejaVu Sans","axes.titleweight":"bold",
                     "text.color":ink,"xtick.color":gray,"ytick.color":gray,"axes.labelcolor":ink})
fig,axs=plt.subplots(2,2,figsize=(12,8.1))
fig.subplots_adjust(top=.818,bottom=.105,left=.083,right=.966,hspace=.72,wspace=.31)
fig.text(.05,.945,'GRUT   /   GROWN NETWORKS AND THE MOBILE CONTINUUM',color=sea,fontsize=10,weight='bold')
fig.text(.05,.891,'Where the predictions separate',fontsize=22,weight='bold')
a,b,c,d=axs.ravel()
def style(ax,title):
    ax.set_title(title,loc="left",pad=13,fontsize=12)
    ax.spines[['right','top','left']].set_visible(False);ax.spines['bottom'].set_color(line)
    ax.set_axisbelow(True);ax.yaxis.grid(True,color=line,alpha=.8,lw=.6)
    ax.tick_params(axis='both',length=0,pad=6)
for ax,title in zip((a,b,c,d),['A    Broad response on the 32,768-site graph','B    Unstable band of the ideal continuum',
                                 'C    Polarization ratio on 63 held-out graphs','D    Response to doubling the observation time']):
    style(ax,title)
raw=load('spectra')[5]
x=np.array(raw["histogram_0025"]).reshape(-1,2).sum(axis=1)
a.bar(np.arange(len(x))*.05+.025,x,width=.046,color=sea)
for i,f in enumerate(load("calibration")["32768"]["targets"]["mixed"]["frequencies"]):
    a.axvline(f,color=rust,lw=1.7,ls='--',label="Predicted lines" if not i else None)
a.set(xlim=(0,2.35),xlabel='Angular frequency in gap units',ylabel='Weight per 0.05 bin')
a.yaxis.set_major_formatter(PercentFormatter(1,0));a.legend(frameon=False,loc="upper right",fontsize=9)
for row,color in zip([v for v in load("dispersion")["samples"] if v['a'] in (5,8)],(rust,sea)):
    k=np.linspace(.00001,1.12,300)
    y=np.array([np.sqrt(max(0.,-poles(z,1.,row['u'],row['c2'],row['alpha'])[0][0])) for z in k])
    b.plot(k,y,lw=2.5,color=color,label="a = %g"%row['a'])
b.set(xlabel='Wave number in reference units',ylabel='Growth rate',ylim=(-.00045,.018),xlim=(0,1.12))
b.legend(frameon=False,loc='upper right',fontsize=9)
c.axhspan(10,15,color="#E5F2EB");c.axhline(10,color=sea,lw=.8);c.axhline(15,color=sea,lw=.8)
for j,(n,v) in enumerate(load('holdout').items()):
    start=58 if j else 1
    c.scatter(np.arange(start,start+len(v['values'])),[r['ratio'] for r in v['values']],s=21,edgecolors='none',
              color=rust if j else sea,label=f'{int(n):,} sites')
c.set(xlabel="Graph in held-out order",ylabel='Density norm ratio at t = 1',xlim=(0,65),ylim=(9.8,15.2))
c.legend(frameon=False,loc='upper right',ncol=2,fontsize=9)
rows=[r for v in load('timing').values() for r in v['rows'] if 'readings' in r]
for j,(k,lab) in enumerate([('instantaneous','Instantaneous'),('damped','Damped'),('inertial','Inertial')]):
    vals=[q['readings'][str(i)][k]['ratio'] for q in rows for i in (1,2)]
    d.bar(j,np.median(vals),width=.58,color=rust if j==0 else sea)
    d.text(j,np.median(vals)+.9,f'{np.median(vals):.2f}×',ha='center',weight='bold',fontsize=10)
d.set_xticks([0,1,2],['Instantaneous','Damped','Inertial'])
d.set(ylabel='Density norm at 1/4 over 1/8',ylim=(0,36),xlabel='Median over 24 fresh graphs and both probes')
fig.text(.05,.016,'A and C use the new coherent hopping model. B uses the original unit calibration. D compares three current laws in simulation.',size=9,color=gray)
fig.savefig(sys.argv[1],dpi=146,facecolor='white')
