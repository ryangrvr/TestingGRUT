"""Tones, space and memory in one run. For THE_WHOLE.md, section 6. A world is grown from tones alone, as in grow_up.py. Then every place gets a direction, all alike, and follows its neighbours by the strength of its contacts, but not strictly. How long does the world remember, against a real space of that kind and against a network with the same contacts put at random?
python tones_remember.py run      the frozen test; writes tones_remember_runs.json
python tones_remember.py score    once; writes tones_remember.json"""
import sys,os,time,json;HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE);ARG=list(sys.argv);sys.argv=['x','n'];import grow_up as g;np=g.np
from multiprocessing import Pool
def life(C,rel,R,cap,seed):# each place in turn, a tenth of them at a time, follows its neighbours by the strength of its contacts
    n=len(C);rng=np.random.default_rng(seed);W=C/C.sum(1).mean()/rel;s=np.zeros((R,n,3));s[...,2]=1;c=[];K=8
    for t in range(1,cap+1):
        for part in np.array_split(rng.permutation(n),K):
            h=np.einsum('ij,rjk->rik',W[part],s,optimize=True);H=np.linalg.norm(h,axis=-1)+1e-9;u=rng.random(H.shape);z=np.clip(1+np.log(u+(1-u)*np.exp(-2*H))/H,-1,1);e=h/H[...,None];r=rng.normal(size=e.shape);r-=(r*e).sum(-1,keepdims=True)*e;r/=np.linalg.norm(r,axis=-1,keepdims=True)+1e-12;s[:,part]=z[...,None]*e+np.sqrt(1-z*z)[...,None]*r
        m=s.mean(1);c.append((m[:,2]/np.linalg.norm(m,axis=1)).mean())
        if len(c)>4 and np.mean(c[-4:])<.5:return t
    return cap
def one(j):
    kind,seed,rel=j;t=time.time();rng=np.random.default_rng(seed);n=60;out=[];lam,_,_=g.bench(kind,n,rng,8);O=np.linalg.qr(np.vstack([np.full(n,n**-.5),rng.normal(size=(n-1,n))]).T)[0].T;O=O*np.sign(O[0,0])
    for w,it in((10,300),(3,300),(1,400),(.3,400),(.1,500),(.03,500)):O,e=g.settle(lam,O,w,it)
    while 1:
        C,_=g.contacts(lam,O);A=g.H.sized(getattr(g.H,kind),n,rng);out.append(dict(places=n,**{k:float(np.mean([life(W,rel,60,1500,q) for q in(1,2)])) for k,W in(('grown',C),('real',A.astype(float)),('network',g.H.M.shuffled(A,rng).astype(float)))}))
        if n>=240:return dict(kind=kind,seed=seed,sizes=out,seconds=time.time()-t)
        O=g.split(O,rng);n*=2;lam,_,_=g.bench(kind,n,rng,3)
        for w,it in((1,200),(.3,300),(.1,400),(.03,500)):O,e=g.settle(lam,O,w,it)
JOBS=[(k,s,.17) for s in(9701,9702,9703,9704) for k in('solid','sheet')]
if __name__=='__main__' and ARG[1]=='run':
    with Pool(4) as p:A=p.map(one,JOBS,chunksize=1)
    json.dump(A,open(f'{HERE}/tones_remember_runs.json','w'),indent=1);print('done',len(A))
if __name__=='__main__' and ARG[1]=='score':
    A=json.load(open(f'{HERE}/tones_remember_runs.json'));gm=lambda x:float(np.exp(np.mean(np.log(x))));T={};ok=[];ctl=[]
    for k in('solid','sheet'):
        for i,n in enumerate((60,120,240)):
            q=[a['sizes'][i] for a in A if a['kind']==k];r=gm([x['grown']/x['real'] for x in q]);w=gm([x['network']/x['real'] for x in q]);T[f'{k}, {n} places']=dict(grown=gm([x['grown'] for x in q]),real=gm([x['real'] for x in q]),network=gm([x['network'] for x in q]),grown_over_real=r,network_over_real=w);ok.append(.75<=r<=1.33);ctl.append(w if n==240 else 1.)
    V='nothing is said' if max(max(c,1/c) for c in ctl)<1.33 else 'it remembers like the space it became' if all(ok) else 'it does not' if sum(ok)<=2 else 'not decided';json.dump(dict(verdict=V,table=T),open(f'{HERE}/tones_remember.json','w'),indent=1);print(V);[print(k,{a:round(b,2) for a,b in v.items()}) for k,v in T.items()]
