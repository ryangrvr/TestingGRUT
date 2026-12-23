"""Written after the scored run. It changes no gate.
python after.py scored_scratch      what the unsettled price was doing, and whether the settled worlds are ordinary"""
import sys,json
import numpy as np
D=sys.argv[1];sys.argv=['x',D,'none']
import four as f
def load(n):return list(map(json.loads,open(f'{f.OUT}/{n}.jsonl')))
R={}
R['a = -3, 16,000 cells, rounds in tenths of the whole run']={t:[round(float(np.mean([x['time'][1]*(16000/x['N'])**.25 for x in q])),1) for q in np.array_split(load(f'-3_16000_{t}'),10)] for t in('short','long')}
R['a = -8, 16,000 cells, the same']={t:[round(float(np.mean([x['time'][1]*(16000/x['N'])**.25 for x in q])),1) for q in np.array_split(load(f'-8_16000_{t}'),10)] for t in('short','long')}
g=(np.arange(101)-50)/40+.0125
def cosine(p):u=np.linspace(-np.pi/2,np.pi/2,20001);c=np.cos(u)**p;w=np.trapezoid(c,u)**2/np.trapezoid(c*c,u);return np.where(abs(g*w)<np.pi/2,np.cos(np.clip(g*w,-np.pi/2,np.pi/2))**p/(np.trapezoid(c,u)/w),0)
R['size of space over time against a round world, cos^3, misfit']={}
for n in f.SIZES:q=np.mean([np.array(x['profile'])/sum(x['profile'])*40 for t in('short','long') for x in load(f'-8_{n}_{t}') if not x['warm']],0);R['size of space over time against a round world, cos^3, misfit'][n]={f'cos^{p}':round(float(abs(q-cosine(p)).sum()/40),3) for p in(1,2,3,4)}
J=json.load(open(f'{f.HERE}/four.json'))['readings']['-8'];R['a = -8, each doubling']={}
for k,o in(('duration',.25),('space',.75),('distance',.25)):
    v,e=np.array(J[k]['values']),np.array(J[k]['errors']);s=np.diff(v);se=(e[1:]**2+e[:-1]**2)**.5
    R['a = -8, each doubling'][k]=dict(power_of_each_doubling=[round(float(x),3) for x in np.diff(np.log(v))/np.log(2)],error=[round(float(x),3) for x in ((e[1:]/v[1:])**2+(e[:-1]/v[:-1])**2)**.5/np.log(2)],step=[round(float(x),2) for x in s],step_error=[round(float(x),2) for x in se],each_step_over_the_last=[round(float(b/a),2) for a,b in zip(s,s[1:])],ordinary_ratio=round(2**o,2))
N=np.array(f.SIZES,float);y,e=np.array(J['distance']['values']),np.array(J['distance']['errors']);fit={}
for name,x in(('N^(1/4) with an offset',N**.25),('logarithm of N',np.log(N))):A=np.stack([x,np.ones(4)],1)/e[:,None];b=np.linalg.lstsq(A,y/e,rcond=None)[0];fit[name]=dict(slope=round(float(b[0]),3),offset=round(float(b[1]),2),misfit=round(float(((A@b-y/e)**2).sum()),1))
R['a = -8, middle distance, two fits with two free numbers, 2 degrees of freedom']=fit
json.dump(R,open(f'{f.HERE}/after.json','w'),indent=1);print(json.dumps(R,indent=1))
