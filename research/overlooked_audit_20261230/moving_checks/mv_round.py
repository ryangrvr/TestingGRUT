import sys;exec(open('mv_check.py').read().split("what=A[1]")[0])
N=int(A[1]);seed=int(A[2]);g=np.random.default_rng(seed);x=m.sphere(N,g);R=np.linalg.norm(x[0]);T,B=m.round_net(x);w=m.curved(x,T,B);c=(N/w['vol'].sum())**.25;n=w['n'];gg=np.tile([1.,1,-1,-1],n);p=gg>0
K=np.zeros((n,4,n,4),complex);np.add.at(K,(w['i'],slice(None),w['j']),w['h']);K=K.reshape(4*n,4*n);K[np.arange(4*n),np.arange(4*n)]+=np.repeat(w['base'],4);K=K/c;H0=gg[:,None]*K
for rho in [float(r) for r in A[3].split(',')]:
    e,u=eigh((H0+H0.conj().T)/2-rho*np.diag(gg));up=u[:,e>0]
    if up.shape[1]!=p.sum():print(N,seed,'depth',rho,'index',up.shape[1]-p.sum(),flush=True);continue
    s=2*rho*np.sort(svdvals(up[p]));print(N,seed,'cells',n,'depth',rho,'hermitian %.0e'%abs(H0-H0.conj().T).max(),'| costs times R/2, one kind: 4 times 1, then 16 times 1.5:',np.round(s[:22]*R/2,2),'| kernel nearest nought %.2f'%abs(e).min(),flush=True)
