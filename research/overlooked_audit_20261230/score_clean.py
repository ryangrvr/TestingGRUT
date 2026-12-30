"""Score of the rerun at depth 3, with the published limits. A weight of nought is kept as nought (reviewer's correction)."""
import json,numpy as np,sys
from lib import cx
R=json.load(open(sys.argv[1] if len(sys.argv)>1 else 'clean_runs.json'));e2=4*np.pi*cx.TWO;print(len(R),'runs')
def calm(x):
    o=cx.world(x['kind'],tuple(x['box']));g=np.random.default_rng(71000+x['draw']);g.normal(size=o.F.shape[0]);t=g.random(4);return float(np.linalg.norm(2*np.pi*np.minimum(t,1-t)/o.box))
for kind,VS in(('rows',(16,81,256)),('chance',(8,32))):
    q={};a={}
    for V in VS:
        X=[x for x in R if x['what']=='matter' and x['kind']==kind and round(np.prod(x['box']))==V];n0=sum(x['costs'] is None for x in X);X=[x for x in X if x['costs']]
        if len(X)<3:continue
        a[V]=np.array([x['costs'][0] for x in X]);q[V]=np.array([x['costs'][0]/calm(x) for x in X]);print(kind,V,'draws',len(X),'index nonzero',n0,'lightest %.3f'%a[V].mean(),'over calm %.3f'%q[V].mean())
    K=sorted(q)
    if len(K)<2:continue
    for nm,d,add in(('plain',a,0),('divided by calm',q,.25)):
        l,h=K[0],K[-1];p=add+np.log(d[l].mean()/d[h].mean())/np.log(h/l);e=np.hypot(d[l].std()/len(d[l])**.5/d[l].mean(),d[h].std()/len(d[h])**.5/d[h].mean())/np.log(h/l);print('   ',kind,nm,f'{l}->{h} power {p:.3f} +- {e:.3f}','LIGHT' if .12<=p<=.5 else 'heavy' if p>.75 else 'never light' if p<.08 else 'not decided')
for kind,BS in(('rows',[(2,2,2,2),(2,2,2,4)]),('chance',[(1.7,)*4,(1.7,1.7,1.7,3.4)])):
    G=[]
    for B in BS:
        X=[x for x in R if x['what']=='light' and x['kind']==kind and tuple(x['box'])==B]
        if len(X)<3:continue
        L=np.array([[(-np.inf if y is None else y) for y in x['logs']] for x in X]);z=int(np.isinf(L).sum());L=L-L[np.isfinite(L)].max();w=np.exp(L);u=X[0]['unit']
        f=lambda i:-np.log((w[i,1].sum()+w[i,2].sum())/(2*w[i,0].sum()))/u
        a=np.arange(len(w));J=[f(np.delete(a,i)) for i in a];s=((len(a)-1)*np.var(J))**.5;G.append(1-e2*f(a));print(kind,B,'draws',len(a),'zero weights',z,'gap %.3f +- %.3f'%(G[-1],e2*s),'draws that count %.1f'%(w[:,0].sum()**2/(w[:,0]@w[:,0])))
    if len(G)==2:print('    kept %.3f'%(G[1]/G[0]))
