"""Matter made of nothing but contacts whose turns do not add up. For LUMPS.md. Uses the meshes of joint48.py.
python lumps.py run      the frozen test; writes lumps_runs.json
python lumps.py score    once; writes lumps.json"""
import sys,os,json
HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE);ARG=list(sys.argv);sys.argv=['x'];import joint48 as j,numpy as np
from scipy import sparse,linalg
from multiprocessing import Pool
KS=(.2,.1,.05)
def tube(o,c,r):# the contacts that lie wholly within r of the point c of space, at any time. Time is the last direction. Which copy of each contact, and where its middle is
    d=o.X[:,:3]-c;m=-np.round(d/o.L);near=np.linalg.norm(d+m*o.L,axis=1)<r;out=[];mid=[]
    for t,f in enumerate(o.faces):
        v=[a[0] for a in f];s=np.array([a[1:] for a in f])
        if near[v].all() and (s[:,:3]-s[0,:3]==m[v]-m[v[0]]).all():out.append(t);g=np.append(m[v[0]],0)-s[0]*np.array([1,1,1,0]);mid.append(np.mean([o.X[a]+o.L*(b+np.append(m[v[0]],0)) for a,b in zip(v,s)],axis=0))
    return np.array(out),np.array(mid),np.nonzero(near)[0]
def planes(o):# half the size of each contact times the projector on its plane: what a unit misfit on it weighs and how it pulls
    u=o.corners[:,1:]-o.corners[:,:1];g=np.linalg.inv(u@u.transpose(0,2,1));return o.area[:,None,None]/2*(u.transpose(0,2,1)@g@u)
def lumps(o,c,r,rng,many=3):# misfits in the tube that leave every place at rest, scaled to weigh 1
    W,mid,near=tube(o,c,r);_,D,_,_,_=o.matrices(np.zeros(4),'area');D=np.asarray(D)[W].real;u,s,vh=np.linalg.svd(D.T/np.linalg.norm(D));k=int((s>1e-10*s[0]).sum());N=vh[k:];P=planes(o)[W];w=N@P[:,3,3];info=dict(contacts=len(W),places=len(near),free=len(N),can_weigh=float(np.linalg.norm(w)/max(np.linalg.norm(P[:,3,3]),1e-300)))
    if len(N)==0 or info['can_weigh']<1e-8:return W,mid,None,P,info
    J=[N.T@w/(w@w)]
    for _ in range(many-1):z=rng.normal(size=len(N));z-=w*(z@w)/(w@w);J.append(J[0]+N.T@z*np.linalg.norm(J[0])/np.linalg.norm(z))
    J=np.array(J).T;T=np.einsum('tk,tab->kab',J,P);rest=T.copy();rest[:,3,3]=0;info.update(weight=[float(x) for x in T[:,3,3]],everything_else_that_pulls=float(abs(rest).max()),too_much_and_too_little=[int((J[:,0]>1e-9).sum()),int((J[:,0]<-1e-9).sum())],wrong_way_share_by_size=[float(-(o.area[W]*np.minimum(J[:,i],0)).sum()/(o.area[W]*abs(J[:,i])).sum()) for i in range(J.shape[1])]);return W,mid,J,P,info
def one(m,r=.95):
    n,seed=m;o=j.Mesh(n,seed);j.rebuild(o);rng=np.random.default_rng(seed+5*10**5);c=rng.random(3)*o.L;c2=(c+o.L/2)%o.L;A=lumps(o,c,r,rng);B=lumps(o,c2,r,rng);res=dict(n=n,seed=seed,L=o.L,cells=len(o.V),full=o.info['volume'],unmatched=o.info['unmatched'],lumps=[A[4],B[4]])
    if A[2] is None or B[2] is None:return res
    res['share_a_contact']=int(len(np.intersect1d(A[0],B[0])));w=rng.uniform(.5,1.5,len(o.V));z=rng.normal(size=3);z/=np.linalg.norm(z);n3=np.append(z,0);P=planes(o);E0=j.E;out=[]
    for k in KS:
        q=k*n3;H,D,F,p,_=o.matrices(q,'area');Hl,Dl,I,pe,_=o.matrices(q,'length');s,t=np.unravel_index(o.unique,o.F.shape);df=o.J[s,t,:]*pe[s,:]/p[s,t,None];L=sparse.coo_matrix((df.ravel(),(np.repeat(np.arange(len(s)),10),o.I[s].ravel())),shape=(len(s),len(o.v))).tocsc();J=[];W=[]
        for G in(A,B):y=np.zeros((len(o.faces),3),complex);f=np.exp(-1j*(G[1]@q));y[G[0]]=G[2]*f[:,None];J.append(y);W.append(np.einsum('tk,t,tab->kab',G[2],f,G[3]))
        J=np.hstack(J);T=np.concatenate(W);held=float(abs(np.asarray(D).conj().T@J).max()/abs(J).max());law=lambda a,b:(a.conj()*b).sum()-.5*np.trace(a).conj()*np.trace(b);Z={}
        for name,H_,D_,J_ in(('size only',H,D,J),('links',Hl,Dl,np.asarray(L.conj().T@J))):x,ck=j.solveq(H_,np.asarray(D_),J_);Z[name]=(J_.conj().T@x,ck['solve'])
        K=j.sparse.coo_matrix(((o.Ha*w[:,None,None]*np.conj(p[:,:,None])*p[:,None,:]).ravel(),(np.repeat(F,10,1).ravel(),np.tile(F,(1,10)).ravel()))).toarray();sc=np.max(abs(K),0)**-.5;Z['uneven steps']=(J.conj().T@(sc[:,None]*np.linalg.solve(sc[:,None]*K*sc,sc[:,None]*J)),0.)
        out.append(dict(k=k,at_rest=held,**{name:dict(solved=float(ck),far=[[float((R[a,3+b]*o.vol*k*k/4/.5).real) for b in range(3)] for a in range(3)],odd=float(abs(R[:3,3:].imag).max()*o.vol*k*k/2)) for name,(R,ck) in Z.items()}))
    res['answers']=out;return res
if __name__=='__main__' and ARG[1]=='try':
    r=one((int(ARG[2]),int(ARG[3])),float(ARG[4]) if len(ARG)>4 else .95);print({k:v for k,v in r.items() if k!='answers'});np.set_printoptions(precision=4,suppress=True,linewidth=170)
    for a in r.get('answers',[]):print(a['k'],f"at rest {a['at_rest']:.0e}",*[(n,f"solved {a[n]['solved']:.0e}",np.array(a[n]['far']).ravel(),f"odd {a[n]['odd']:.1e}") for n in('size only','links','uneven steps')],sep='\n   ')
MESHES=[(30+i,701+i) for i in range(12)]
def score():
    R=json.load(open(f'{HERE}/lumps_runs.json'));G=[r for r in R if 'answers' in r];far=lambda r,n:np.array([a[n]['far'] for a in r['answers']]);long=lambda z:(4*z[2]-z[1])/3;V={};T={}
    ok=all(r['full']<1e-9 and r['unmatched']==0 for r in R) and all(r['share_a_contact']==0 and all(a['at_rest']<1e-9 and a[n]['solved']<1e-6 for a in r['answers'] for n in('size only','links')) for r in G);ctl=float(np.median([abs(long(far(r,'uneven steps'))-1).max() for r in G])) if G else 0
    V['can misfits alone weigh something']='yes' if len(G)>=10 else 'no' if len(G)<=2 else 'not decided';other=max(l['everything_else_that_pulls'] for r in G for l in r['lumps']);V['is anything but the weight felt far away']='no' if other<1e-9 else 'yes'
    for n in('size only','links'):
        d=np.array([abs(long(far(r,n))-1).max() for r in G]);fall=np.array([abs(far(r,n)[1]-1).max()/abs(far(r,n)[2]-1).max() for r in G]);T[n]=dict(very_long_worst=float(d.max()),very_long_middle=float(np.median(d)),at_005_worst=float(max(abs(far(r,n)[2]-1).max() for r in G)),falls_by=[float(fall.min()),float(fall.max())]);V['two lumps, '+n]='nothing is said' if not ok or ctl<.3 else "Einstein's law" if d.max()<.01 else "not Einstein's law" if d.max()>.05 else 'not decided'
    json.dump(dict(verdict=V,checks=bool(ok),spacetimes_with_lumps=len(G),of=len(R),control_off_by_median=ctl,everything_else_that_pulls=other,wrong_way_share_by_size=[min(x for r in G for l in r['lumps'] for x in l['wrong_way_share_by_size']),max(x for r in G for l in r['lumps'] for x in l['wrong_way_share_by_size'])],table=T),open(f'{HERE}/lumps.json','w'),indent=1);print(open(f'{HERE}/lumps.json').read())
if __name__=='__main__' and ARG[1]=='run':
    with Pool(4) as p:A=p.map(one,MESHES[::-1],chunksize=1)
    json.dump(A,open(f'{HERE}/lumps_runs.json','w'),indent=1,default=float);print('done',len(A))
if __name__=='__main__' and ARG[1]=='score':score()
