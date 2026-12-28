"""Do places that hold a turn get neighbours that change? For MOVING_NEIGHBOURS.md. The limit in which halves are many: each place is at a turn x, a unit list of four numbers, and moves. The law knows no names: energy of motion, and a cost if two places are alike. Nothing in it says who is near to whom.
python moving_neighbours.py run      the frozen tests, some minutes on four cores; writes moving_neighbours_runs.json
python moving_neighbours.py score    once; writes moving_neighbours.json"""
import sys,os,json,time,math
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__));ARG=list(sys.argv);C=np.linspace(-1,1,40001)
def spots(m):return sum((k+1)**2 for k in range(m+1))
def cost(m):# how alike two places are that may have up to m halves on each side: the square of the overlap of their two spots. 1 if they are the same. And its slope
    u0,u1=np.ones_like(C),2*C;d=u0.copy()
    for k in range(1,m+1):d=d+(k+1)*u1;u0,u1=u1,2*C*u1-u0
    f=(d/spots(m))**2;return f,np.gradient(f,C)
class World:
    def __init__(w,n,m,T,seed,way):
        w.n=n;w.rng=np.random.default_rng(seed);w.f,w.g=cost(m) if way!='blunt' else ((1+C)/2,np.full_like(C,.5));w.e=spots(m)/n if way=='poor' else 2/n if way=='blunt' else 1.# worlds with few halves have more places at each spot. Their cost is made smaller in the same measure, so that every place pays as much in all worlds
        x=w.rng.normal(size=(n,4));w.x=x/np.linalg.norm(x,axis=1)[:,None];w.T=T;w.v=w.warm(n)
    def warm(w,k):
        v=w.rng.normal(size=(w.n,4))*w.T**.5;return v-(v*w.x).sum(1)[:,None]*w.x
    def force(w,x):
        c=np.clip(x@x.T,-1,1);i=(c+1)*20000;a=i.astype(int);np.minimum(a,39999,out=a);g=w.g[a]+(i-a)*(w.g[a+1]-w.g[a]);np.fill_diagonal(g,0);F=-w.e*(g@x);return F-(F*x).sum(1)[:,None]*x
    def go(w,x,v,steps,dt=.02):
        F=w.force(x)
        for _ in range(steps):
            v=v+dt/2*F;s=np.linalg.norm(v,axis=1)[:,None];s=np.maximum(s,1e-300);x,v=x*np.cos(s*dt)+v/s*np.sin(s*dt),v*np.cos(s*dt)-x*s*np.sin(s*dt);x=x/np.linalg.norm(x,axis=1)[:,None];v=v-(v*x).sum(1)[:,None]*x;F=w.force(x);v=v+dt/2*F
        return x,v
    def energy(w):c=np.clip(w.x@w.x.T,-1,1);f=np.interp(c,C,w.f);np.fill_diagonal(f,0);return .5*(w.v**2).sum()/w.n,.5*w.e*f.sum()/w.n
def answers(w,x,v,who,steps):# each of these places is pushed a very little, in a copy of the world. Who has felt it a short time later, and how much?
    x0,v0=w.go(x,v,steps);R=np.zeros((len(who),w.n))
    for a,i in enumerate(who):p=w.rng.normal(size=4);p-=(p@x[i])*x[i];u=v.copy();u[i]+=1e-5*p/np.linalg.norm(p);y,z=w.go(x,u,steps);r=((z-z*0-v0)**2).sum(1);r[i]=0;R[a]=r/1e-10
    return R
top=lambda R,q=4:[set(np.argsort(-r)[:q].tolist()) for r in R]
WAITS=(.5,1.,2.,4.,8.)
def film(j):
    way,n,m,T,seed,sign=j;t0=time.time();w=World(n,m,T,seed,way);w.e*=sign
    for _ in range(20):w.x,w.v=w.go(w.x,w.v,25);w.v=w.warm(n)
    unit=(2*math.pi**2/spots(m))**(1/3)/(3*T)**.5;S=lambda f:max(1,int(round(f*unit/.02)));w.x,w.v=w.go(w.x,w.v,S(3.));who=w.rng.choice(n,min(n,24),replace=False);K=S(.4)# times are counted in how long it takes to cross the room of one spot
    def near(x):c=x@x.T;np.fill_diagonal(c,-2);return top(c[who])# who is most alike in what they hold. Used for the question of prediction only
    A=answers(w,w.x,w.v,who,K);N1=near(w.x);out=dict(way=way,places=n,halves_up_to=m,seed=seed,sign=sign,share_of_four=float(np.mean([np.sort(r)[::-1][:4].sum()/r.sum() for r in A])),by_chance=4/(n-1));x,v=w.x,w.v;last=0.;out['same_partners_after']={}
    for h in WAITS:
        x,v=w.go(x,v,S(h-last));last=h;B=answers(w,x,v,who,K);out['same_partners_after'][str(h)]=float(np.mean([len(a&b)/4 for a,b in zip(top(A),top(B))]))
        if h==2.:
            N2=near(x);y,z=w.go(x,v,S(.1));D=answers(w,y,z,who,K);G=dict(new=[],old=[],other=[])# a little later, with a fresh push in another direction
            for a,(i,p,q) in enumerate(zip(who,N1,N2)):
                tot=D[a].sum();rest=[k for k in range(n) if k not in p|q and k!=i];G['new']+=[D[a,k]/tot for k in q-p];G['old']+=[D[a,k]/tot for k in p-q];G['other']+=[D[a,k]/tot for k in w.rng.choice(rest,min(4,len(rest)),replace=False)]
            out.update(newly_near=len(G['new']),**{k:(float(np.mean(g)) if g else None) for k,g in G.items()})
    e=w.energy();c=x@x.T;np.fill_diagonal(c,-1);out.update(sum_of_all=float(np.linalg.norm(x.sum(0))/n),motion=float(e[0]),paid=float(e[1]),nearest=float(np.degrees(np.arccos(c.max(1))).mean()),seconds=time.time()-t0);return out
JOBS=[(way,n,2 if way=='poor' else m,.1,s,1) for n,m in((385,9),(140,6)) for way in('rich','poor','blunt') for s in range(9701,9707)]
if __name__=='__main__' and ARG[1]=='run':
    from multiprocessing import Pool
    with Pool(4) as p:A=p.map(film,JOBS,chunksize=1)
    json.dump(A,open(f'{HERE}/moving_neighbours_runs.json','w'),indent=1);print('done',len(A))
if __name__=='__main__' and ARG[1]=='score':
    A=json.load(open(f'{HERE}/moving_neighbours_runs.json'));M={}
    for way in('rich','poor','blunt'):
        for n in(140,385):
            g=[a for a in A if a['way']==way and a['places']==n];m=lambda k:float(np.mean([a[k] for a in g if a[k] is not None]));M[f'{way} {n}']=dict(share_of_four=m('share_of_four'),by_chance=g[0]['by_chance'],same_partners_after={h:float(np.mean([a['same_partners_after'][h] for a in g])) for h in map(str,WAITS)},new=m('new'),old=m('old'),other=m('other'),nearest=m('nearest'),sum_of_all=m('sum_of_all'),motion=m('motion'),paid=m('paid'))
    r,R=M['rich 140'],M['rich 385'];low=max(M['poor 385']['share_of_four'],M['blunt 385']['share_of_four']);both=(r,R);say=lambda y,n:'yes' if y else 'no' if n else 'not decided'
    V=dict(a_few_partners_however_large_the_world=say(min(r['share_of_four'],R['share_of_four'])>=.7 and R['share_of_four']>=.9*r['share_of_four'] and low<=.3,R['share_of_four']<=.3),they_last_a_while_and_change=say(all(x['same_partners_after']['0.5']>=.3 and x['same_partners_after']['8.0']<=.1 for x in both),any(x['same_partners_after']['8.0']>=.5 or x['same_partners_after']['0.5']<.1 for x in both)),new_partners_take_over=say(all(x['new']>=5*max(x['old'],x['other']) for x in both),all(x['new']<=2*max(x['old'],x['other']) for x in both)))
    json.dump(dict(verdicts=V,means=M),open(f'{HERE}/moving_neighbours.json','w'),indent=1);print(json.dumps(V,indent=1));[print(k,{a:(round(b,3) if isinstance(b,float) else {c:round(d,2) for c,d in b.items()}) for a,b in v.items()}) for k,v in M.items()]
if __name__=='__main__' and ARG[1]=='pilot':
    from multiprocessing import Pool
    J=[(way,n,m if way=='rich' else 2,.1,s,1) for n,m in((14,2),(30,3),(55,4)) for way in('rich','poor') for s in(1,2)]+[('rich',55,4,.1,1,-1)]
    with Pool(4) as p:
        for r in p.imap(film,J):print({k:(round(v,3) if isinstance(v,float) else {a:round(b,2) for a,b in v.items()} if isinstance(v,dict) else v) for k,v in r.items()},flush=True)
