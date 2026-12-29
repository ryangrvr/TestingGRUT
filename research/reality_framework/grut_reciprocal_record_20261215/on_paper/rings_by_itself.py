"""Which disturbances of a calm world keep going by themselves, and do they have a definite mass? The law on places by chance, both sides of a wall agreeing on its shape, time turned at the end. A wave exp(i k x - i w t) keeps going by itself if the law has it without a push. All such w are looked for, also those that grow or fade. For BY_ITSELF.md.
python rings_by_itself.py run     the frozen test; writes rings_by_itself_runs.json
python rings_by_itself.py score   once; writes rings_by_itself.json"""
import sys,os,json,time;ARG8=list(sys.argv);sys.argv=['x','n'];import real_time as r;np=r.np;HERE=r.HERE
def law(o,q):# the law for one wave, and how it changes with the pitch
    I,m=o['I'],o['m'];x=o['cm'];ph,pm=np.exp(1j*(x@q)),np.exp(-1j*(x@q));K=o['H']*pm[:,:,None]*ph[:,None,:];d=-(x[:,None,:,3]-x[:,:,None,3])*K;i,j=np.repeat(I,10,1).ravel(),np.tile(I,(1,10)).ravel();M=np.zeros((m,m),complex);N=np.zeros((m,m),complex);np.add.at(M,(i,j),K.ravel());np.add.at(N,(i,j),d.ravel());return M,N
def shift(o,q):# what comes from moving places only
    n,m=o['n'],o['m'];D=np.zeros((m,4*n),complex);a=(o['v']@q)/2;W=2*o['v'];rr=np.arange(m)
    for i in range(4):np.add.at(D,(rr,4*o['E'][:,0]+i),-W[:,i]*np.exp(-1j*a));np.add.at(D,(rr,4*o['E'][:,1]+i),W[:,i]*np.exp(1j*a))
    return np.linalg.qr(D)[0]
def step(o,k,w):# one step towards a pitch at which the law needs no push
    q=np.append(np.asarray(k,float),0)+np.array([0,0,0,1j*w]);M,N=law(o,q);R,L=shift(o,q),shift(o,-q).conj();n=R.shape[1];A=np.block([[M,L],[R.conj().T,np.zeros((n,n))]]);X=np.linalg.inv(A)[:len(M),:len(M)];t=np.sum(X.T*N);return -1/t
def loose_world(n,seed):# the rule as it is: sizes agree, shapes only within their spread
    import soft_world as sw;return sw.world(n,seed)
def loose_law(o,q,g=1.):
    L=o['links'];I,m=o['I'],o['m'];ph,pm=np.exp(1j*(o['cm']@q)),np.exp(-1j*(o['cm']@q));i,j=np.repeat(I,10,1).ravel(),np.tile(I,(1,10)).ravel();M=np.zeros((m,m),complex);np.add.at(M,(i,j),(o['H']*pm[:,:,None]*ph[:,None,:]).ravel());a=[];b=[];v=[]
    for S,(c,R,x),(d,W,y) in o['pieces']:
        f=lambda s:np.hstack([R*np.exp(1j*s*((o['cm'][c]-x)@q)),-W*np.exp(1j*s*((o['cm'][d]-y)@q))]);J=np.concatenate([I[c],I[d]]);a.append(np.repeat(J,20));b.append(np.tile(J,20));v.append((f(-1).T@S@f(1)).ravel())
    np.add.at(M,(np.concatenate(a),np.concatenate(b)),1j/g*np.concatenate(v));return M
def loose_shift(o,q):
    L=o['links'];n,m=o['n'],o['m'];rr=np.arange(L['m']);D=np.zeros((L['m'],4*n),complex);a=(o['v']@q)/2;W=2*o['v']
    for i in range(4):np.add.at(D,(rr,4*o['E'][:,0]+i),-W[:,i]*np.exp(-1j*a));np.add.at(D,(rr,4*o['E'][:,1]+i),W[:,i]*np.exp(1j*a))
    seen=np.unique(o['I'].ravel(),return_index=True)[1];c,b=np.divmod(seen,10);Z=np.zeros((m,4*n),complex);Z[o['I'][c,b]]=np.einsum('sk,sk,skd->sd',o['G'][c,b],np.exp(1j*(L['cm'][c]@q))*np.exp(-1j*(o['cm'][c,b]@q))[:,None],D[L['I'][c]]);return np.linalg.qr(Z)[0]
def loose_step(o,k,w,g=1.):
    p=lambda w:np.append(np.asarray(k,float),0)+np.array([0,0,0,1j*w]);h=1e-4;M=loose_law(o,p(w),g);N=(loose_law(o,p(w+h),g)-loose_law(o,p(w-h),g))/2/h;R,L=loose_shift(o,p(w)),loose_shift(o,-p(w)).conj();n=R.shape[1];X=np.linalg.inv(np.block([[M,L],[R.conj().T,np.zeros((n,n))]]))[:len(M),:len(M)];return -1/np.sum(X.T*N)
K=.3# the wave along which is looked, so that gravity's ripple stands at .3 and not at nought
def search(o,st,starts):# first gravity's own ripple. It is divided out, twice for its two shapes and twice for its way back. Then everything else
    k=[0,0,K];w=K+.01+.004j
    for _ in range(30):
        d=st(o,k,w);w+=d*min(1,.05/abs(d))
        if abs(d)<1e-7:break
    g=w;F=[]
    for a in starts:
        w=a
        for it in range(30):
            u=-1/st(o,k,w)-2/(w-g)-2/(w+g)-sum(1/(w-f) for f in F);d=-1/u;d*=min(1,.3/abs(d));w+=d
            if abs(d)<1e-7 or abs(w.real)>2.6 or abs(w.imag)>1.8:break
        if abs(d)<1e-7 and abs(w-g)>.02 and abs(w+g)>.02 and all(abs(w-f)>1e-4 for f in F):F.append(w)
    return g,F
def signs(o,top=3.6,h=.05):# all steady pitches without a wave, by the change of a sign. Everything is real there
    W=np.arange(.1,top,h);out=[];Q=lambda w:np.array([0,0,0,1j*w])
    for a,b in zip(W[:-1],W[1:]):
        R,L=shift(o,Q((a+b)/2)),shift(o,-Q((a+b)/2)).conj();k=R.shape[1];s=lambda w:np.linalg.slogdet(np.block([[law(o,Q(w))[0],L],[R.conj().T,np.zeros((k,k))]]).real)[0];x,y=s(a),s(b)
        if x!=y:
            for _ in range(18):
                c=(a+b)/2
                if s(c)==x:a=c
                else:b=c
            out.append(float(a))
    return out
GRID=[a+1j*b for a in(.5,1.,1.5,2.) for b in(-.8,-.3,.3,.8)]
def job(j):
    kind,n,seed=j;t=time.time()
    if kind=='same shape':o=r.cells(n,seed,r.EUC);s=signs(o);g,F=search(o,step,[z for z in GRID if z.imag>0])
    else:o=loose_world(n,seed);s=None;g,F=search(o,loose_step,GRID[::2] if seed%2 else GRID[1::2])
    return dict(kind=kind,places=n,seed=seed,ripple=[g.real,g.imag],steady=s,others=[[f.real,f.imag] for f in F],seconds=time.time()-t)
if __name__=='__main__' and ARG8[1:]==['pilot']:
    from multiprocessing import Pool
    with Pool(4) as p:
        for x in p.imap_unordered(job,[('same shape',8,1),('same shape',12,5),('loose',8,1),('loose',8,2)]):print({k:(np.round(v,4).tolist() if k!='kind' and v is not None else v) for k,v in x.items()},flush=True)
JOBS=[('loose',8,s) for s in(1301,1302,1303,1304,1305,1306)]+[('same shape',n,s) for n,s in((16,1201),(16,1202),(16,1203),(16,1204),(12,1211),(12,1212),(12,1213),(12,1214),(8,1221),(8,1222),(8,1223),(8,1224))]
if __name__=='__main__' and ARG8[1:]==['run']:
    from multiprocessing import Pool
    with Pool(4) as p:A=p.map(job,JOBS,chunksize=1)
    json.dump(A,open(f'{HERE}/rings_by_itself_runs.json','w'),indent=1);print('done',round(max(a['seconds'] for a in A)))
if __name__=='__main__' and ARG8[1:]==['score']:
    A=json.load(open(f'{HERE}/rings_by_itself_runs.json'));S=[a for a in A if a['kind']=='same shape'];L=[a for a in A if a['kind']=='loose'];sound=all(abs(complex(*a['ripple'])/K-1)<=.01 for a in A);low=[(a['steady'] or [None])[0] for a in S];have=[x for x in low if x];med=float(np.median(have)) if have else None
    D='nothing is said' if not sound else 'yes' if len(have)==len(S) and max(abs(x/med-1) for x in have)<=.05 else 'no' if len(have)<len(S) or max(have)/min(have)>=1.1 else 'not decided'
    cx=[complex(*f) for a in S for f in a['others']];Z=[complex(*f) for a in L for f in a['others']];G='nothing is said' if not sound else 'yes' if not [z for z in cx+Z if z.imag>1e-3 and .02<z.real<2] else 'no'
    P=[z for z in Z if 0<z.real<2 and abs(z.imag)<=.05*z.real];T='nothing is said' if not sound else 'no' if not P else 'not decided'
    json.dump(dict(own_notes_are_the_same_in_all_worlds=D,nothing_grows=G,the_rule_has_a_lasting_note_of_its_own=T,lowest_notes=low,least=min(have) if have else None,ripple_off=float(max(abs(complex(*a['ripple'])/K-1) for a in A)),fading=[[z.real,z.imag] for z in Z],also_in_the_exact_law=[[z.real,z.imag] for z in cx]),open(f'{HERE}/rings_by_itself.json','w'),indent=1);print(open(f'{HERE}/rings_by_itself.json').read())
