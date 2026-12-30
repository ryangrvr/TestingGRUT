"""Does a loose end with its hands kept apart really run light in a world that trembles? Not only: has it no mass term. For THE_CHAIN.md, link 1.
python really_light.py run     the frozen test; writes really_light_runs.json
python really_light.py score   once; writes really_light.json"""
import sys,os,json,time,itertools as it;ARG10=list(sys.argv);sys.argv=['x','n'];HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE)
import numpy as np,stay_light as sl
from stay_light import GA,G5,grid,own_ripples,trembling
from scipy.linalg import eigvals
def ripples(o,which):# held: only what the law holds upright. all: also what it pushes away, as strong as if it were held
    from seven_places import one_cell
    if which=='held':return own_ripples(o)[0]
    H=np.zeros((len(o.s0),)*2);memo={}
    for c,Q in enumerate(o.Q):
        k=tuple(np.round((Q-Q[0]).ravel(),9))
        if k not in memo:memo[k]=one_cell(Q,np.ones(4))[0]
        np.add.at(H,(o.I[c][:,None],o.I[c][None]),memo[k])
    w,u=np.linalg.eigh(H);k=abs(w)>1e-8*abs(w).max();return u[:,k]/np.sqrt(abs(w[k]))
class End:# the rule that keeps the hands apart, for any wave, also with a pitch in real time. The dagger in it is replaced by what it is for a plain wave, G5 A G5, which can be continued
    def __init__(s,o,rho=1.):s.o,s.rho,s.w,s.n=o,rho,np.repeat(o.vol,4)**-.5,4*len(o.vol);s.u=np.kron(np.sqrt(o.vol)[:,None],np.eye(4))/np.sqrt(o.vol.sum());s.g=np.tile(np.diag(G5).real,len(o.vol))
    def rule(s,q):
        q=np.asarray(q);A=s.o.law(q).toarray()*s.w[:,None]*s.w[None]-s.rho*np.eye(s.n)
        if np.isrealobj(q):u,sv,v=np.linalg.svd(A);s.gap=float(sv.min());return np.eye(s.n)+u@v
        B=s.g[:,None]*A*s.g[None];l,X=np.linalg.eig(B@A);s.turned=float((l.real/abs(l)).min());return np.eye(s.n)+A@(X/np.sqrt(l))@np.linalg.inv(X)
    def goes(s,q):return s.u.T@np.linalg.solve(s.rule(q),s.u)-np.eye(4)/2# how it gets from the even state to the even state
strength=lambda G,q:(1j/4*np.trace(np.einsum('a,aij->ij',q,GA)@G)).real# one over the cost of moving, 1 or a steady number if it runs light
def pitch(goes,k,W=(.7,.9,1.1,1.3)):# at which pitch it runs by itself with the wave k
    om=k*np.array(W);M=np.array([np.linalg.inv(goes(np.array([k,0,0,1j*w]))) for w in om]);c=np.linalg.solve(np.vander(om,4,increasing=True).astype(complex),M.reshape(4,-1)).reshape(4,4,4);O,I=np.zeros((4,4)),np.eye(4);w=eigvals(np.block([[O,I,O],[O,O,I],[-c[0],-c[1],-c[2]]]),np.block([[I,O,O],[O,I,O],[O,O,c[3]]]));w=w[np.isfinite(w)];return w[np.argsort(abs(w-k))][:4]
def impostor(b):# the reviewer's: no mass term, and yet nothing that runs
    def goes(q):s=np.sin(q)+0j;s=s+np.array([b,0,0,0]);a=(1-np.cos(q)).sum()-1;return np.linalg.inv(np.eye(4)+(a*np.eye(4)+1j*np.einsum('a,aij->ij',s,GA))/np.sqrt(a*a+(s*s).sum()+0j))-np.eye(4)/2
    return goes
def job(j):
    kind,net,seed,h,which=j;t=time.time();g=np.random.default_rng(seed);R=dict(kind=kind,net=net,seed=seed,which=which)
    if kind=='impostor':G=impostor(net);R.update(strength=[strength(G(np.array([k,0,0,0.])),np.array([k,0,0,0.])) for k in(.3,.1)],pitch=[[z.real/.3,z.imag/.3] for z in pitch(G,.3)[:2]]);return R
    o=sl.net(net,np.full(4,net**.25),seed) if kind=='chance' else grid(net,np.array(net,float));o.shape(o.s0)
    if h:B=ripples(o,which);x=B@g.normal(size=B.shape[1]);R['trembling']=trembling(o,x,h)
    e=End(o)
    if kind=='volume':R.update(cost=float(np.sqrt((abs(np.linalg.inv(e.goes(np.zeros(4))))**2).mean())),volume=float(np.prod(net)),gap=e.gap);return dict(R,seconds=time.time()-t)
    if kind=='reach':
        D=abs(e.rule(np.zeros(4)).reshape(len(o.vol),4,len(o.vol),4)).max((1,3));z=o.Q.mean(1)[:,3];d=abs(z[:,None]-z[None]);d=np.minimum(d,net[3]-d);R.update(reach=[float(D[(d>=a-.25)&(d<a+.25)].max()) for a in(0,1,2,3,4,5)],gap=e.gap);return dict(R,seconds=time.time()-t)
    k=.3;q=np.array([k,0,0,0.]);S=strength(e.goes(q),q);gap=e.gap;w=pitch(e.goes,k);L=np.array(o.box);far=[]
    for _ in range(12):p=(g.random(4)-.5)*2*np.pi/L;far.append(float(np.linalg.svd(e.rule(p),compute_uv=False)[-1]/np.linalg.norm(p)))
    low=np.sort(np.linalg.svd(e.rule(np.zeros(4)),compute_uv=False))[:6];R.update(strength=S,pitch=[[z.real/k,z.imag/k] for z in w[:2]],gap=gap,least_over_wave=min(far),low=[float(a) for a in low],safe=e.turned);return dict(R,seconds=time.time()-t)
JOBS=[('volume',(2,2,2,2),s,.1,'held') for s in range(1541,1547)]+[('runs',(2,2,1,2),s,h,w) for s,h,w in((1501,.1,'held'),(1502,.1,'held'),(1503,.2,'held'),(1504,.1,'all'),(1505,.1,'all'),(1506,.2,'all'))]+[('chance',8,s,1e-4,'held') for s in(1511,1512)]+[('reach',(1,1,1,12),s,.1,'held') for s in(1521,1522)]+[('volume',n,s,.1,'held') for n in((2,2,1,2),(2,2,1,1)) for s in range(1541,1547)]+[('impostor',4/3,0,0,''),('impostor',0.,0,0,'')]
if __name__=='__main__' and ARG10[1:]==['run']:
    from multiprocessing import Pool
    with Pool(4) as p:A=p.map(job,JOBS,chunksize=1)
    json.dump(A,open(f'{HERE}/really_light_runs.json','w'),indent=1);print('done',round(max(a.get('seconds',0) for a in A)))
def light(a):return max(abs(complex(*z)-1) for z in a['pitch'])<=.1 and .5<=(a['strength'][0] if isinstance(a['strength'],list) else a['strength'])<=2 and (a.get('least_over_wave',1)>=.5) and (a.get('low',[0]*4+[9])[4]>=.5) and a.get('gap',1)>=.2 and (not isinstance(a['strength'],list) or a['strength'][1]>=.5)
if __name__=='__main__' and ARG10[1:]==['score']:
    A=json.load(open(f'{HERE}/really_light_runs.json'));k=lambda s:[a for a in A if a['kind']==s];bad,good=k('impostor');P=k('runs')+k('chance');ok=[light(a) for a in P];V={}
    V['the_test_can_tell']='yes' if light(good) and not light(bad) else 'no';V['an_end_really_runs_light']='nothing is said' if V['the_test_can_tell']=='no' else 'yes' if all(ok) else 'no' if sum(ok)<=len(ok)/2 else 'not decided'
    r=[a['reach'][5]/a['reach'][0] for a in k('reach')];V['it_reaches_only_near']='yes' if max(r)<=1e-3 else 'no' if min(r)>=.1 else 'not decided';v={}
    for a in k('volume'):v.setdefault(a['volume'],[]).append(a['cost'])
    x=sorted((a,float(np.sqrt(np.mean(np.square(b))))) for a,b in v.items());p=float(np.polyfit(np.log([a for a,_ in x]),np.log([b for _,b in x]),1)[0]);V['what_is_left_at_rest_fades_with_volume']='yes' if p<=-.3 else 'no' if p>=0 else 'not decided'
    json.dump(dict(verdicts=V,pitch_off_most=max(abs(complex(*z)-1) for a in P for z in a['pitch']),strength=[min(a['strength'] for a in P),max(a['strength'] for a in P)],least_over_wave=min(a['least_over_wave'] for a in P),fifth_state=min(a['low'][4] for a in P),gap=min(a['gap'] for a in P),reach=[a['reach'] for a in k('reach')],left_at_rest=x,power=p,impostor=bad),open(f'{HERE}/really_light.json','w'),indent=1);print(open(f'{HERE}/really_light.json').read())
def again(j):# the same once more. The cost at waves by chance is told against that of the same net when it is calm
    kind,net,seed,h,which=j;t=time.time();g=np.random.default_rng(seed);o=sl.net(net,np.full(4,net**.25),seed) if kind=='chance' else grid(net,np.array(net,float));o.shape(o.s0);W=[(g.random(4)-.5)*2*np.pi/o.box for _ in range(12)];e=End(o);cost=lambda e:np.array([np.linalg.svd(e.rule(p),compute_uv=False)[-1] for p in W]);c=cost(e);B=ripples(o,which);x=B@g.normal(size=B.shape[1]);h=trembling(o,x,h);e=End(o);d=cost(e);q=np.array([.3,0,0,0.]);S=strength(e.goes(q),q);gap=e.gap;w=pitch(e.goes,.3);low=np.sort(np.linalg.svd(e.rule(np.zeros(4)),compute_uv=False))[:6];return dict(kind=kind,net=net,seed=seed,which=which,trembling=h,strength=S,pitch=[[z.real/.3,z.imag/.3] for z in w[:2]],gap=gap,cost_against_calm=float((d/c).min()),low=[float(a) for a in low],seconds=time.time()-t)
if __name__=='__main__' and ARG10[1:]==['again']:
    from multiprocessing import Pool
    J=[('chance',8,s,1e-4,'held') for s in(1571,1572)]+[('runs',(2,2,1,2),s,h,w) for s,h,w in((1561,.1,'held'),(1562,.2,'held'),(1563,.1,'held'),(1564,.1,'all'),(1565,.2,'all'),(1566,.1,'all'))]
    with Pool(2) as p:A=p.map(again,J,chunksize=1)
    json.dump(A,open(f'{HERE}/really_light_again_runs.json','w'),indent=1);print('done',round(max(a['seconds'] for a in A)))
if __name__=='__main__' and ARG10[1:]==['last']:
    A=json.load(open(f'{HERE}/really_light_again_runs.json'));imp=dict(strength=[strength(impostor(4/3)(np.array([k,0,0,0.])),np.array([k,0,0,0.])) for k in(.3,.1)],pitch=[[z.real/.3,z.imag/.3] for z in pitch(impostor(4/3),.3)[:2]]);ok=[max(abs(complex(*z)-1) for z in a['pitch'])<=.1 and .5<=a['strength']<=2 and a['cost_against_calm']>=.8 and a['low'][4]>=.5 and a['gap']>=.2 for a in A]
    V='nothing is said' if light(imp) else 'yes' if all(ok) else 'no' if sum(ok)<=len(ok)/2 else 'not decided';json.dump(dict(an_end_really_runs_light=V,pitch_off_most=max(abs(complex(*z)-1) for a in A for z in a['pitch']),strength=[min(a['strength'] for a in A),max(a['strength'] for a in A)],cost_against_calm_least=min(a['cost_against_calm'] for a in A),fifth_state_least=min(a['low'][4] for a in A),gap_least=min(a['gap'] for a in A),impostor_passes=light(imp)),open(f'{HERE}/really_light_again.json','w'),indent=1);print(open(f'{HERE}/really_light_again.json').read())
