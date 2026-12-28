"""Write, send, read: one law for all three. For THE_ONE_MODEL.md, section 6. The law of the steps in real time, contacts that agree only on their size, spacetimes without order, as in real_time.py. A resting body breaks into two parts that fly apart. That is written. A ripple carries it. Far away one reads how fast it came, how a resting mass pulls, and the mark that stays when the ripple has passed.
python end_to_end.py run      the frozen test; writes end_to_end_runs.json
python end_to_end.py score    once; writes end_to_end.json"""
import sys,os,json,time;ARG=list(sys.argv);sys.argv=['x','n'];import real_time as r;np=r.np;HERE=r.HERE;ETA=r.REAL
def breaks(q,V,M=1.):# a mass at rest that breaks at one moment into two equal parts with velocities V and -V, seen by the wave q. It keeps energy and momentum
    g=1/np.sqrt(1-V@V);parts=[np.append(s*V,1.)*M/2 for s in(1,-1)];rest=np.array([0,0,0,M]);T=sum(np.outer(p,p)/p[3]*(1/((q@p)/p[3])) for p in parts)-np.outer(rest,rest)/M/((q@rest)/M);return -1j*T
def world(j):
    n,seed,k=j;t=time.time();o=r.only_size(r.cells(n,seed,ETA));vol=o['V'].sum();rng=np.random.default_rng(seed+10**6);out=[]
    for _ in range(3):
        u=rng.normal(size=3);u/=np.linalg.norm(u);e=np.linalg.svd(u[None])[2][1:];V=rng.normal(size=3);V*=rng.uniform(.2,.8)/np.linalg.norm(V);tt=np.zeros((2,4,4));tt[0,:3,:3]=(np.outer(e[0],e[0])-np.outer(e[1],e[1]))/2**.5;tt[1,:3,:3]=(np.outer(e[0],e[1])+np.outer(e[1],e[0]))/2**.5
        q=k*np.append(u,0.);T=np.zeros((1,4,4));T[0,3,3]=1.;a,c0=r.answer(o,q,T);pull=(a[0,0]/vol).real;want=r.einstein(T,q,ETA)[0,0]# a resting mass and its pull on another
        for v in(.95,1.05):
            q=k*np.append(u,v);S=np.concatenate([tt.astype(complex),breaks(q,V)[None]]);a,c=r.answer(o,q,S);E=r.einstein(S,q,ETA);m=a[:2,2]/vol;w=E[:2,2]# the mark: the change of shape across the way of the ripple
            out.append(dict(mark_over_pull=float(abs(np.vdot(w,m)/np.vdot(w,w))/(pull/want)),sideways=float(np.linalg.norm(m-w*np.vdot(w,m)/np.vdot(w,w))/np.linalg.norm(m)),speed=float(np.linalg.norm(V)),near_light=v,checks=max(c['still'],c['miss'],c0['still'],c0['miss'])))
        out[-1]['pull_over_wanted']=float(pull/want/r.FACTOR);out[-1]['light']=r.light(o,u,k)
    return dict(places=n,seed=seed,k=k,full=float(o['full']),readings=out,seconds=time.time()-t)
JOBS=[(30,s,.00625) for s in range(561,565)]+[(16,s,.00625) for s in range(551,559)]
if __name__=='__main__' and ARG[1]=='pilot':
    for j in((16,1,.00625),(16,2,.00625)):print(json.dumps(world(j)))
if __name__=='__main__' and ARG[1]=='run':
    from multiprocessing import Pool
    with Pool(4) as p:A=p.map(world,JOBS,chunksize=1)
    json.dump(A,open(f'{HERE}/end_to_end_runs.json','w'),indent=1);print('done',len(A))
if __name__=='__main__' and ARG[1]=='score':
    A=json.load(open(f'{HERE}/end_to_end_runs.json'));g=[a for a in A if a['full']<1e-9 and max(q['checks'] for q in a['readings'])<1e-2];R=[q for a in g for q in a['readings']];m=np.array([abs(q['mark_over_pull']-1) for q in R]);side=np.array([q['sideways'] for q in R]);L=np.array([x for q in R if 'light' in q for x in q['light']]);P=np.array([abs(q['pull_over_wanted']-1) for q in R if 'light' in q]);ok=len(A)-len(g)<=2;say=lambda y,n:'nothing is said' if not ok else 'yes' if y else 'no' if n else 'not decided'
    V=dict(the_mark_is_as_the_pull_foretells=say((m<.01).mean()>=.95 and m.max()<.1 and np.median(side)<.01,(m>.1).mean()>.5),the_ripple_comes_with_light=say(L.max()<1e-3,np.median(L)>1e-2))
    json.dump(dict(verdicts=V,worlds=len(A),worlds_that_pass_the_checks=len(g),readings=len(R),mark_over_pull_off=dict(median=float(np.median(m)),worst=float(m.max())),sideways=dict(median=float(np.median(side)),worst=float(side.max())),speed_off_light=dict(median=float(np.median(L)),worst=float(L.max())),pull_off=dict(median=float(np.median(P)),worst=float(P.max()))),open(f'{HERE}/end_to_end.json','w'),indent=1);print(open(f'{HERE}/end_to_end.json').read())
