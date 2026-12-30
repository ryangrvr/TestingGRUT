"""Gravity and matter in a world whose net is not fixed. Places are thrown evenly by volume, the cells are built anew for each shape of space, and matter is active. For THE_MOVING_WORLD.md.
python moving.py run      the frozen tests; writes moving_runs.json
python moving.py score    once; writes moving.json"""
import sys,os,json,time,itertools as it
ARG20=list(sys.argv);sys.argv=['x','n'];HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE)
import numpy as np,stay_light as sl
from scipy.linalg import eigh
G5=np.diag(sl.G5).real
def operator(Q,P):# the hop of an end through each piece of a net of flat cells, each cell drawn at its own place: from cell, to cell, block, and the sum that stays
    n=len(Q);e=Q[:,1:]-Q[:,:1];vol=abs(np.linalg.det(e))/24;g=np.linalg.inv(e).transpose(0,2,1);g=np.concatenate([-g.sum(1,keepdims=True),g],1);A=-4*vol[:,None,None]*g;return vol,A
def flat(X,box,cells=None):# a closed flat world with these places. With cells given, the net is an old one, only drawn in the new shape
    if cells is None:# far enough out that no copy of a place is missed
        for reach in(2.2,2.8,3.5,4.4):
            cells=sl.st.closed_box(X,np.asarray(box,float),reach*(np.prod(box)/len(X))**.25);Q=X[cells[0]]+cells[1]*box
            if abs(abs(np.linalg.det(Q[:,1:]-Q[:,:1])).sum()/24/np.prod(box)-1)<1e-9:break
    o=sl.Net(X,box,cells);vol,A=operator(o.Q,o.P);a=np.array([A[p[0],p[1]] for p in o.P]);s=np.linalg.norm(a,axis=1);S=np.zeros(len(vol));np.add.at(S,o.i,s);np.add.at(S,o.j,s);v=vol**-.5;f=(v[o.i]*v[o.j])[:,None,None];G=np.einsum('ca,aij->cij',a,sl.GA);one=s[:,None,None]*np.eye(4);return dict(n=len(vol),i=o.i,j=o.j,h1=-(one-G)/2*f,h2=-(one+G)/2*f,base=S/2/vol,D=o.D/np.asarray(box),cells=(o.V,o.Z))
def weight(w,t,rho=1.):# minus the logarithm of the weight of all rounds of one kind of end, the hands kept apart. Counted so that a state that does not take part counts one
    n=w['n'];e=np.exp(2j*np.pi*(w['D']@t))[:,None,None] if t is not None else 1.;A=np.zeros((n,4,n,4),complex);np.add.at(A,(w['i'],slice(None),w['j']),w['h1']*e);np.add.at(A,(w['j'],slice(None),w['i']),w['h2']*np.conj(e));A=A.reshape(4*n,4*n);A[np.arange(4*n),np.arange(4*n)]+=np.repeat(w['base'],4)-rho;H=np.tile(G5,n)[:,None]*A;_,u=eigh(H.astype(np.complex64),driver='evr',subset_by_value=(0,np.inf),check_finite=False,overwrite_a=True);p=np.nonzero(np.tile(G5,n)>0)[0];return np.inf if u.shape[1]!=len(p) else -2*float(np.linalg.slogdet(u[p])[1])
P=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]]);I2=np.eye(2);GB=np.array([np.kron(P[0],p) for p in P]+[np.kron(P[1],I2),np.kron(P[2],I2)]);E4=np.eye(4)
def round_net(X):# a closed round world: places on a sphere in four dimensions, cut by empty spheres. The cells are the flat faces of the body that they span
    from scipy.spatial import ConvexHull
    h=ConvexHull(X);return h.simplices,h.neighbors
def curved(X,T,B):# the hop of an end from cell to cell over such a world. The direction of an end turns as little as it must
    n=len(T);Q=X[T];e=Q[:,1:]-Q[:,:1];_,_,v=np.linalg.svd(e);N=v[:,4];N=N*np.sign(np.einsum('ca,ca->c',N,Q.mean(1)))[:,None];M=np.concatenate([e,N[:,None]],1);vol=abs(np.linalg.det(M))/24;g=np.linalg.inv(M)[:,:,:4].transpose(0,2,1);g=np.concatenate([-g.sum(1,keepdims=True),g],1);A=-4*vol[:,None,None]*g
    i=np.repeat(np.arange(n),5);j=B.ravel();a=A.reshape(-1,5);s=np.linalg.norm(a,axis=1);t=a/s[:,None];S=np.zeros(n);np.add.at(S,i,s);gN=np.einsum('ca,aij->cij',N,GB);w,W=np.linalg.eigh(gN);W=W[:,:,::-1]# first the two states of one hand, then of the other
    c=np.einsum('pa,pa->p',N[i],N[j]);U=(E4+gN[i]@gN[j])/np.sqrt(2+2*c)[:,None,None];H=-s[:,None,None]*(E4-1j*gN[i]@np.einsum('pa,aij->pij',t,GB))/2@U/np.sqrt(vol[i]*vol[j])[:,None,None];return dict(n=n,i=i,j=j,h=W[i].conj().transpose(0,2,1)@H@W[j],base=S/2/vol,vol=vol)
def round_weight(w,rho):# as weight(), for a round world. rho in units of one place per unit of space
    n=w['n'];A=np.zeros((n,4,n,4),complex);np.add.at(A,(w['i'],slice(None),w['j']),w['h']);A=A.reshape(4*n,4*n);A[np.arange(4*n),np.arange(4*n)]+=np.repeat(w['base'],4)-rho;g=np.tile([1.,1,-1,-1],n);H=g[:,None]*A;w['off']=float(abs(H-H.conj().T).max());_,u=eigh(H.astype(np.complex64),driver='evr',subset_by_value=(0,np.inf),check_finite=False,overwrite_a=True);p=np.nonzero(g>0)[0];return np.inf if u.shape[1]!=len(p) else -2*float(np.linalg.slogdet(u[p])[1])
def sphere(N,g):# places thrown evenly on a sphere of volume N
    x=g.normal(size=(N,5));return x/np.linalg.norm(x,axis=1)[:,None]*(N*3/8/np.pi**2)**.25
STRAIN=.8
PRICE=.124# what one kind of end adds for each cell, from a pilot on 24 flat nets
def cells(x):
    from scipy.spatial import ConvexHull
    return ConvexHull(x).simplices
def neighbours(h,N):
    M=np.zeros((N,N),bool)
    for a in range(5):
        for b in range(5):
            if a!=b:M[h[:,a],h[:,b]]=True
    return M
def walk(N,T,cost,g):# places wander on a round world by their chances. How many of the neighbours of half time are still there at the end, beyond chance?
    x=g.normal(size=(N,5));x/=np.linalg.norm(x,axis=1)[:,None];e=cost(x);d=.5;acc=tot=0;keep=[]
    for s in range(T):
        for _ in range(N):
            i=g.integers(N);y=x.copy();y[i]+=d*g.normal(size=5);y[i]/=np.linalg.norm(y[i]);f=cost(y);tot+=1
            if g.random()<np.exp(min(0.,e-f)):x,e=y,f;acc+=1
        if s<T//2 and s%5==4:d=min(2,d*(1.3 if acc>.4*tot else .75 if acc<.2*tot else 1));acc=tot=0
        if s==T//2:old=neighbours(cells(x),N);keep=[]
        if s>=T//2:keep.append((len(cells(x)),np.linalg.eigvalsh(x.T@x/N)[-1]))
    new=neighbours(cells(x),N);r=(old.mean()+new.mean())/2*N/(N-1);o=(old&new).sum()/old.sum();return dict(kept=float((o-r)/(1-r)),taken=acc/max(tot,1),step=float(d),cells=float(np.mean([k[0] for k in keep])),longest=float(np.mean([k[1] for k in keep])))
def ends_cost(kinds,extra):# all rounds of so many kinds of end, and an extra price per cell. The unit of length is such that the body has one place per unit of space
    def f(x):
        T,B=round_net(x);w=curved(x,T,B);v=w['vol'].sum();c=(len(x)/v)**.25;w['h']=w['h']/c;w['base']=w['base']/c;return kinds*round_weight(w,1.)+extra*len(T)
    return f
def job(a):
    t=time.time();what=a[0];g=np.random.default_rng(a[-1])
    if what=='flat':
        N=12;L=N**.25;U=g.random((N,4));tw=g.random(4);b=L*np.exp(STRAIN*np.array([1.,-1,0,0])/2/2**.5);o=flat(U*L,np.full(4,L));p=flat(U*b,b);q=flat(U*b,b,o['cells']);r=dict(rest=weight(o,tw),rebuilt=weight(p,tw),frozen=weight(q,tw),cells=[o['n'],p['n']])
    if what=='count':
        N=12;L=N**.25;U=g.random((N,4));b=L*np.exp(STRAIN*np.array([1.,-1,0,0])/2/2**.5);n=[]
        for B in(np.full(4,L),b):
            for reach in(2.2,2.8,3.5):
                V,Z=sl.st.closed_box(U*B,B,reach);Q=(U*B)[V]+Z*B
                if abs(abs(np.linalg.det(Q[:,1:]-Q[:,:1])).sum()/24/N-1)<1e-9:break
            n.append(len(V))
        r=dict(cells=n)
    if what=='round':r=dict(places=a[1],cells=len(cells(sphere(a[1],g))))
    if what=='price':r=dict(price=a[1],**walk(40,200,lambda x:a[1]*len(cells(x)),g))
    if what=='ends':r=dict(kinds=a[1],extra=a[2],**walk(20,a[3],ends_cost(a[1],a[2]),g))
    return dict(what=what,seed=a[-1],seconds=round(time.time()-t,1),**r)
JOBS=[('ends',k,e,120,100+s) for k,e in((1,0.),(24,0.),(24,-24*PRICE),(4,0.)) for s in(0,1)]+[('round',6400,s) for s in range(24)]+[('price',p,s) for p in(-24*PRICE,-2.65,-1.,-.6,-.4,-.2,0.,PRICE,.3,.5,.7,1.,24*PRICE) for s in(0,1)]+[('flat',s) for s in range(8000,8480)]+[('count',s) for s in range(20000,22400)]+[('round',n,s) for n,m in((1600,24),(400,100),(100,400)) for s in range(m)]
def careful(a):# in rare cases the cells of a small box cannot be built without overlap. Such nets are left out and counted
    try:return dict(job(a),name=repr(a))
    except AssertionError:return dict(what='left out',of=a[0],seed=a[-1],name=repr(a))
if __name__=='__main__' and ARG20[1:]==['run']:
    from multiprocessing import Pool
    f=f'{HERE}/moving_runs.json';R=json.load(open(f)) if os.path.exists(f) else [];key=lambda x:(x['what'],x['seed'],x.get('places'),x.get('price'),x.get('kinds'),x.get('extra'));done={key(x) for x in R if x['what']!='left out'};names={x.get('name') for x in R};ka=lambda a:(a[0],a[-1],a[1] if a[0]=='round' else None,a[1] if a[0]=='price' else None,a[1] if a[0]=='ends' else None,a[2] if a[0]=='ends' else None);JOBS=[a for a in JOBS if ka(a) not in done and repr(a) not in names];print('still to do',len(JOBS),flush=True)
    with Pool(4) as p:
        for x in p.imap_unordered(careful,JOBS,chunksize=1):
            R.append(x)
            if len(R)%50==0:json.dump(R,open(f'{HERE}/moving_runs.json','w'));print(len(R),'of',len(JOBS),flush=True)
    json.dump(R,open(f'{HERE}/moving_runs.json','w'));print('all done')
if __name__=='__main__' and ARG20[1:]==['score']:
    R=json.load(open(f'{HERE}/moving_runs.json'));G=lambda w:[x for x in R if x['what']==w];O={'left_out':{w:sum(x['what']=='left out' and x['of']==w for x in R) for w in('flat','count')}}
    f=G('flat');r=np.array([[x['rest'],x['rebuilt'],x['frozen'],*x['cells']] for x in f]);ok=np.isfinite(r[:,:3]).all(1);r=r[ok];n=np.array([x['cells'] for x in G('count')]);dn=n[:,1]-n[:,0];d=r[:,1]-r[:,0];c=r[:,4]-r[:,3];b=np.cov(d,c)[0,1]/c.var(ddof=1);h=d-b*c;N=12;F=2/N/STRAIN**2;m=F*(h.mean()+b*dn.mean());e=F*np.hypot(h.std()/len(h)**.5,b*dn.std()/len(dn)**.5);z=F*(r[:,2]-r[:,0]);z,ze=z.mean(),z.std()/len(z)**.5
    O['strain']=dict(nets=len(r),left_out=int((~ok).sum()),frozen=[float(z),float(ze)],rebuilt=[float(m),float(e)],price_per_cell_used=float(b),verdict='nothing is said' if e>.012 or abs(z)<5*ze else 'the moving net gives way' if abs(m)<=2.5*e and abs(m-z)>=3*e else 'the moving net resists' if abs(m)>=5*e and abs(m)>=.5*abs(z) else 'not decided')
    q={k:np.array([x['cells'] for x in G('round') if x['places']==k])/k for k in(100,400,1600,6400)};K=np.array(sorted(q));y=np.array([q[k].mean() for k in K]);s=np.array([q[k].std(ddof=1)/len(q[k])**.5 for k in K]);A=np.stack([np.ones(4),K**-.5,1/K],1)/s[:,None];C=np.linalg.inv(A.T@A);p=C@A.T@(y/s);ex=y-p[0];O['size']=dict(places=K.tolist(),cells_per_place=y.tolist(),errors=s.tolist(),in_an_endless_world=[float(p[0]),float(C[0,0]**.5)],when_the_radius_doubles=[float(ex[2]/ex[0]),float(ex[3]/ex[1])]);w=O['size']['when_the_radius_doubles'][1];O['size']['verdict']='like Einstein' if .2<=w<=.3 else 'like a resistance' if w>.8 else 'like four derivatives' if w<.1 else 'not decided'
    def state(v):v=np.array(v);return 'liquid' if (v<.2).all() else 'frozen' if (v>.5).all() else 'between'
    O['price']={str(round(k,3)):dict(kept=[round(x['kept'],2) for x in G('price') if x['price']==k],cells=[round(x['cells'],1) for x in G('price') if x['price']==k],state=state([x['kept'] for x in G('price') if x['price']==k])) for k in sorted({x['price'] for x in G('price')})}
    O['ends']={f'{k} kinds, extra price {round(e,2)}':dict(kept=[round(x['kept'],2) for x in G('ends') if x['kinds']==k and x['extra']==e],taken=[round(x['taken'],2) for x in G('ends') if x['kinds']==k and x['extra']==e],state=state([x['kept'] for x in G('ends') if x['kinds']==k and x['extra']==e])) for k,e in sorted({(x['kinds'],x['extra']) for x in G('ends')})}
    json.dump(O,open(f'{HERE}/moving.json','w'),indent=1);print(open(f'{HERE}/moving.json').read())
