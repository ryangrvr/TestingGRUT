"""Does gravity still reach far when matter is active? Closed rounds of ends push on the net. If that push changes when the net is strained, although space stays flat, then a ripple of gravity costs something at every length, and it no longer reaches far. For THE_CHAIN.md, link 3."""
import sys,os,json,time,math,itertools as it;ARG11=list(sys.argv);sys.argv=['x','n'];HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE)
import numpy as np,stay_light as sl
from stay_light import GA,grid
def strained(o,M):# the same net in a flat space that is strained by M. Nothing is curved, no turn is needed
    Q=o.Q@M;e=Q[:,1:]-Q[:,:1];o.vol=abs(np.linalg.det(e))/24;g=np.linalg.inv(e).transpose(0,2,1);g=np.concatenate([-g.sum(1,keepdims=True),g],1);A=-4*o.vol[:,None,None]*g;N=len(o.vol);o.A=A[o.i,np.array([p[1] for p in o.P])];o.a=np.linalg.norm(o.A,axis=1);o.U=np.tile(np.eye(4,dtype=complex),(len(o.i),1,1));o.S=np.zeros(N);np.add.at(o.S,o.i,o.a);np.add.at(o.S,o.j,o.a);return o
def push(o,Q,rho=1.):# minus the logarithm of the determinant, for each place: what one kind of end adds to the law. First with the hands apart, then by the old rule
    w=np.repeat(o.vol,4)**-.5;a=b=0
    for q in Q:
        K=o.law(q).toarray()*w[:,None]*w[None];b-=np.linalg.slogdet(K)[1];u,s,v=np.linalg.svd(K-rho*np.eye(len(K)));a-=np.linalg.slogdet(np.eye(len(K))+u@v)[1]
    n=len(o.X)*len(Q);return a/n,b/n
def strain(e,x):w,u=np.linalg.eigh(e);return (u*np.exp(x*w/2))@u.T# lengths change by exp(x e): no volume, if e has no trace
E1=np.diag([1,-1,0,0.])/2**.5;E2=np.zeros((4,4));E2[0,1]=E2[1,0]=1/2**.5;E3=np.diag([1,1,-1,-1.])/2;E4=np.zeros((4,4));E4[0,1]=E4[1,0]=E4[2,3]=E4[3,2]=.5;SHAPES=dict(stretch=E1,shear=E2,two_and_two=E3,two_shears=E4)
def zone(o,L,rng=None):x=(np.arange(L)+.5)/L*2*np.pi;return np.array(list(it.product(x,repeat=4)))/o.box if rng is None else (rng.random((L,4))*2*np.pi)/o.box
def own(o,M,Q):# the same for the closed rounds of gravity's own ripples: half the logarithm of all that costs something, for each place
    from seven_places import one_cell
    H=[one_cell(q@M,np.ones(4))[0] for q in o.Q];cm=np.array([[(q[a]+q[b])/2 for a,b in sl.PAIRS] for q in o.Q]);t=0;n=len(o.s0)
    for q in Q:
        A=np.zeros((n,n),complex);p=np.exp(1j*(cm@q))
        for c in range(len(o.Q)):np.add.at(A,(o.I[c][:,None],o.I[c][None]),H[c]*p[c].conj()[:,None]*p[c][None])
        w=abs(np.linalg.eigvalsh(A));t+=.5*np.log(w[w>1e-7*w.max()]).sum();k=(w>1e-7*w.max()).sum()
    return t/len(o.X)/len(Q),int(k)
if __name__=='__main__' and ARG11[1:]==['pilot']:
    o=grid((1,1,1,1),(1.,)*4)
    for L in(3,4,5):
        t=time.time();Q=zone(o,L);p0=push(strained(o,np.eye(4)),Q);R={}
        for nm,e in SHAPES.items():
            x=.1;a,b=push(strained(o,strain(e,x)),Q),push(strained(o,strain(e,-x)),Q);R[nm]=[('first %.3f'%((a[i]-b[i])/2/x),'second %.3f'%((a[i]+b[i]-2*p0[i])/x/x)) for i in(0,1)]
        print('zone',L,'push at rest',np.round(p0,3),'%.0fs'%(time.time()-t));[print('    ',nm,'hands apart',r[0],'| old rule',r[1],flush=True) for nm,r in R.items()]
if __name__=='__main__' and ARG11[1:]==['own']:
    for nm,o in(('rows',grid((1,1,1,1),(1.,)*4)),('chance 1',sl.net(8,np.full(4,8**.25),1)),('chance 2',sl.net(8,np.full(4,8**.25),2)),('chance 3',sl.net(8,np.full(4,8**.25),3))):
        Q=zone(o,4) if nm=='rows' else zone(o,6,np.random.default_rng(7));z,k=own(o,np.eye(4),Q);print(nm,'at rest %.2f'%z,'kept',k,{s:'%.3f'%((own(o,strain(e,.1),Q)[0]+own(o,strain(e,-.1),Q)[0]-2*z)/.01) for s,e in SHAPES.items()},flush=True)
def job(s):
    t=time.time();g=np.random.default_rng(s);o=sl.net(8,np.full(4,8**.25),s);Q=zone(o,2,g);P=zone(o,6,g);R=dict(seed=s,cells=len(o.Q),matter={},own={});p0=push(strained(o,np.eye(4)),Q);z=own(o,np.eye(4),P)[0]
    for n in('stretch','shear'):a,b=push(strained(o,strain(SHAPES[n],.2)),Q),push(strained(o,strain(SHAPES[n],-.2)),Q);R['matter'][n]=[(a[i]+b[i]-2*p0[i])/.04 for i in(0,1)]
    for n in SHAPES:R['own'][n]=(own(o,strain(SHAPES[n],.05),P)[0]+own(o,strain(SHAPES[n],-.05),P)[0]-2*z)/.0025
    return dict(R,at_rest=[p0[0],p0[1],z],seconds=time.time()-t)
if __name__=='__main__' and ARG11[1:]==['run']:
    from multiprocessing import Pool
    with Pool(2) as p:A=p.map(job,range(1601,1611),chunksize=1)
    json.dump(A,open(f'{HERE}/matter_active_runs.json','w'),indent=1);print('done',round(max(a['seconds'] for a in A)))
if __name__=='__main__' and ARG11[1:]==['score']:
    A=json.load(open(f'{HERE}/matter_active_runs.json'));m=np.array([[a['matter'][n][0] for n in('stretch','shear')] for a in A]).mean(1);old=np.array([[a['matter'][n][1] for n in('stretch','shear')] for a in A]).mean(1);w=np.array([list(a['own'].values()) for a in A]);e=m.std(ddof=1)/len(m)**.5;V=dict(active_matter_resists_strain_of_a_fixed_net='yes' if abs(m.mean())>=5*e and abs(m.mean())>=.01 else 'no' if abs(m.mean())<.01 else 'not decided',so_do_gravitys_own_rounds='yes' if (abs(w).max(1)>=1).sum()>=8 else 'no' if abs(w).max()<.1 else 'not decided')
    mu=abs(m.mean());json.dump(dict(verdicts=V,matter=[float(m.mean()),float(e)],matter_by_the_old_rule=[float(old.mean()),float(old.std(ddof=1)/len(old)**.5)],own=[float(np.median(abs(w))),float(abs(w).max())],reach_in_steps_for_one_kind=float(.5/mu**.5),reach_in_steps_for_24_kinds=float(.5/(24*mu)**.5),at_rest=np.mean([a['at_rest'] for a in A],0).tolist()),open(f'{HERE}/matter_active.json','w'),indent=1);print(open(f'{HERE}/matter_active.json').read())
