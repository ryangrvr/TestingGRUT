"""Checks of moving.py at c3760b06. GRUT_ON_PAPER is the folder .../on_paper of that commit. near, round, sign: python mv_check.py near"""
import sys,os;P=os.environ['GRUT_ON_PAPER'];sys.path.insert(0,P);A=list(sys.argv);sys.argv=['x','n']
import numpy as np,moving as m
from scipy.linalg import eigh,svdvals
what=A[1]
if what=='near':# how many pairs of places are neighbours anyway? The liquid test reads "neighbours beyond chance"
    for N in(20,30,40,80,160,400):
        g=np.random.default_rng(N);r=[];o=[]
        for _ in range(12 if N<200 else 3):
            a,b=[m.neighbours(m.cells(m.sphere(N,g)),N) for _ in(0,1)];r.append(a.sum()/N/(N-1))
        print('places',N,'share of all pairs that are neighbours %.3f'%np.mean(r),'| pairs that are not: %.0f of %d'%((1-np.mean(r))*N*(N-1)/2,N*(N-1)/2),flush=True)
if what=='round':# is the end on a round world right? One kind of end on a sphere of radius R has its lowest costs at 2/R, four states of each hand, then sixteen at 3/R
    for N in(100,200,400):
        g=np.random.default_rng(N);x=m.sphere(N,g);R=np.linalg.norm(x[0]);T,B=m.round_net(x);w=m.curved(x,T,B);c=(N/w['vol'].sum())**.25;n=w['n']
        for rho in(1.,2.,3.):
            K=np.zeros((n,4,n,4),complex);np.add.at(K,(w['i'],slice(None),w['j']),w['h']*c);K=K.reshape(4*n,4*n)/c**0;K[np.arange(4*n),np.arange(4*n)]+=np.repeat(w['base']*c,4)-rho;gg=np.tile([1.,1,-1,-1],n);H=gg[:,None]*K;e,u=eigh((H+H.conj().T)/2);p=gg>0;up=u[:,e>0]
            s=2*rho*np.sort(svdvals(up[p])) if up.shape[1]==p.sum() else np.array([0.]);print('places',N,'cells',n,'depth',rho,'index',up.shape[1]-p.sum(),'| hands',float(abs(H-H.conj().T).max()).__round__(12),'| costs times R (2,2,2,2 then 3 x 16 expected):',np.round(s[:12]*R,2),'| nearest kernel level %.3f'%abs(e).min(),flush=True)
        if N==200 and len(A)>2:break
if what=='sign':# does the number of cells for each place rise or fall when space is round?
    for N,k in((100,300),(400,80),(1600,12)):
        g=np.random.default_rng(N);v=[len(m.cells(m.sphere(N,g)))/N for _ in range(k)];print('round, places',N,'cells for each place %.3f +- %.3f'%(np.mean(v),np.std(v)/k**.5),flush=True)
    print('flat endless space: 158.9*... measured on closed flat worlds below')
    for N,k in((12,40),(60,12),(200,4)):
        v=[];g=np.random.default_rng(N)
        for _ in range(k):b=np.full(4,N**.25);V,Z=m.sl.st.closed_box(g.random((N,4))*b,b,2.8);v.append(len(V)/N)
        print('flat, places',N,'%.3f +- %.3f'%(np.mean(v),np.std(v)/k**.5),flush=True)
