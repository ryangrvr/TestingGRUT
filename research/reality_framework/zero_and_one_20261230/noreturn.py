"""If what is outside never comes back in, does something inside always stay the same?   python noreturn.py"""
import io,contextlib,json
import numpy as np
with contextlib.redirect_stdout(io.StringIO()):
    import outer as o
K,Bs,E,N,null,inner,jj=o.K,o.Bs,o.E,o.N,o.null,o.inner,o.jj;out={}
rk=lambda A:int(np.linalg.matrix_rank(A,tol=1e-7));orth=lambda A:(lambda u,s,v:v[:int((s>1e-7).sum())])(*np.linalg.svd(A,full_matrices=False))
ii=E['in x in = in'][:,inner];slots=('change','before','after')
def fixes(k):r=np.zeros((8,3*K));r[:,k*K:(k+1)*K]=np.array([b[:,0] for b in Bs]).T;return r          # the 1 of this slot is left alone
print('which one state is left alone by all that survives, before any sign is asked for:')
for name,c in(('nothing comes back in',('in x out = out','out x in = out')),('out acts, but is not acted on by "before"',('out x out = in','in x out = out')),('the third pair',('out x out = in','out x in = out'))):
    G=orth(null(np.vstack([E['in x in = in']]+[E[x] for x in c])).T[:,inner])
    for k in range(3):
        F=orth(null(np.vstack([ii,fixes(k)])).T);same=rk(np.vstack([G,F]))==len(G)==len(F)
        if same:print('   %-44s = exactly the %d that leave the 1 of "%s" alone'%(name,len(G),slots[k]));out[name]=slots[k]
c=('in x out = out','out x in = out');G=null(np.vstack([E['in x in = in']]+[E[x] for x in c]+[N])).T;print('with the sign: %d in all six slots, %d seen inside'%(len(G),rk(G[:,inner])))
m=[[sum(x*b for x,b in zip(g[k*K:(k+1)*K],Bs)) for k in range(6)] for g in G];ad=np.array([[np.concatenate([(p[k]@q[k]-q[k]@p[k]).ravel() for k in range(6)]) for q in m] for p in m]);w,y=np.linalg.eigh(np.einsum('abz,cbz->ac',ad,ad));Z=y[:,w<1e-9].T;print('charges among them:',len(Z))
t=[sum(a*b[k] for a,b in zip(Z[0],m)) for k in range(6)];q0=(-jj@t[2])[0,0]
for k in range(6):e=np.linalg.eigvalsh(1j*t[k]/q0);print('   %-9s size of the charges, in units of the electron: %s'%(o.names[k],{round(float(a),3)+0.:int((abs(abs(e)-a)<1e-6).sum()) for a in sorted(set(np.round(abs(e),6)))}))
u=np.zeros((1,3*K));print('B-L is among what survives:',end=' ')
W=[x for x in o.left(c)];print('no' if len(W)==1 and not np.allclose(W[0][2:4],W[0][4:6]) else 'yes');json.dump(out,open('noreturn.json','w'),indent=1)
