"""Read after the score of LARGER.md: how do the two beginnings differ, and what does each give by itself?
python larger_after.py scratch      about three minutes; writes larger_after.json"""
import sys,os,json
import numpy as np
OUT=os.path.abspath(sys.argv[1]);HERE=os.path.dirname(os.path.abspath(__file__));sys.argv=['larger.py',OUT,'none'];import larger as l
b=l.b;N=b.N;R={}
def look(z,n):
    P=np.concatenate([np.ones((len(z),1)),z[:,6:]],1);V=np.cumsum(P,1);P=P/P.sum(1)[:,None];r=np.arange(P.shape[1]);m=(P*r).sum(1);p=z[:,2]-100/3*np.log(z[:,0]/n);h=len(z)//2
    e=lambda x:[round(float(x.mean()),4),round(float(abs(x[:h].mean()-x[h:].mean())/2),4)] if h else round(float(x.mean()),4)# mean, and half the difference between the halves
    return dict(points=e(p),spread_over_mean=e(np.sqrt((P*r**2).sum(1)-m**2)/m),within={k:e(V[:,k]) for k in(4,8,12,16)},from_6_to_12_steps=e(V[:,12]/V[:,6]),each=[round(float(x),1) for x in p],spread_each=[round(float(x),3) for x in np.sqrt((P*r**2).sum(1)-m**2)/m])
for n in N:R[f'ordinary space, {n} cells']=look(l.read(''.join(b.sphere(b.V[n],9000+i) for i in range(16))),n)
for K in b.KINDS:
    for k in b.BEGIN:
        for n in N:R[f'{K} of each, from {k}, {n} cells']=look(l.read(open(f'{OUT}/both_{K}_{n}_{k}.txt').read()),n)
        R[f'{K} of each, from {k}, {l.NEW} cells, while settling']=look(l.read(''.join(x[2:] for x in open(f'{OUT}/trace_{K}_{k}.txt') if x.startswith('w '))),l.NEW)
G={}
for a in ['ordinary space']+[f'{K} of each, from {k}' for K in b.KINDS for k in b.BEGIN]:
    p=[R[f'{a}, {n} cells']['points'][0] for n in N];d=np.exp(np.array(p)/100);c=np.cbrt(N);g=np.diff(d)/np.diff(c);G[a]=dict(points=p,power=[round(float(x),3) for x in np.diff(p)/(100*np.diff(np.log(N)))],gain_per_step=[round(float(x),3) for x in g],ratio=round(float(g[1]/g[0]),3))
R['each beginning by itself']=G;json.dump(R,open(f'{HERE}/larger_after.json','w'),indent=1)
for k,v in G.items():print(k,v)
for k,v in R.items():
    if k in G or 'settling' in k or k.startswith('each'):continue
    print(k,v['points'],v['spread_over_mean'],v['within'],v['from_6_to_12_steps'])
