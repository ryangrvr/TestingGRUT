"""An audit of the 48 comparisons of issue 36 (joint48.py is the reviewer's program, as posted). For KINDS_OF_MATTER.md.
python joint_audit.py folder    two minutes on four cores; writes joint_audit.json. The folder is for scratch files"""
import sys,os,json
HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE);ARG=list(sys.argv);sys.argv=['x'];import joint48 as j,numpy as np
from scipy import sparse
from multiprocessing import Pool
KS=(.1,.05,.025);AX=([0,0,0,1],[1,2,3,4])
def flat(o):d=np.linalg.norm(o.Q[:,:,None]-o.Q[:,None],axis=3);return 24*o.V/d.max((1,2))**4# volume against the longest side
def one(m):
    o=j.Mesh(*m);j.rebuild(o);(val,ds,rows,cols),_=j.stencil(o);f=flat(o);cond=np.linalg.cond(o.J);thin=int(np.argmin(f));bad=int(np.argmax(cond));out=[]
    for a,ax in enumerate(AX):
        n,z,T=j.direction(ax);R={}
        for k in KS:
            q=n*k;Hl,Dl,I,pe,_=o.matrices(q,'length');H,D,F,p,_=o.matrices(q,'area');Jl=o.source(q,T,'length',I,pe);own=o.source(q,T,'area',F,p);M=sparse.coo_matrix((val*np.exp(1j*(ds@q)),(rows,cols)),shape=(len(o.v),len(o.faces))).tocsc();joint=M.conj().T@Jl
            def swap(c):# the cell c alone goes over from the joint reading to its own
                h=np.einsum('eij,pij->ep',o.h[c],T)*o.V[c]*j.moments((o.Q@q)[[c]])[0];l=np.zeros_like(Jl);np.add.at(l,I[c],h*np.conj(pe[c])[:,None]);b=np.zeros_like(own);np.add.at(b,F[c],(o.inv[c].T@h)*np.conj(p[c])[:,None]);return joint-M.conj().T@l+b
            S={'joint':joint,'own':own,'joint, flattest cell on its own':swap(thin),'joint, worst inversion on its own':swap(bad)};x,ck=j.solveq(H,D,np.hstack(list(S.values())));K=list(S);xl,cl=j.solveq(Hl,Dl,Jl);R['lengths',k]=Jl.conj().T@xl*k*k/(4*o.vol)
            for u,a_ in enumerate(K):R[a_,k]=S[a_].conj().T@x[:,6*u:6*u+6]*k*k/(4*o.vol)
            R['push joint, read own',k]=S['own'].conj().T@x[:,:6]*k*k/(4*o.vol);R['worst check',k]=max(ck['solve'],cl['solve'],ck['source'])
        r=dict(n=m[0],seed=m[1],axis=a,cells=len(o.V),flattest=[thin,float(f[thin])],worst_inversion=[bad,float(cond[bad]),int((f<f[bad]).sum())],check=max(R['worst check',k] for k in KS))
        for w in('joint','own','push joint, read own','lengths','joint, flattest cell on its own','joint, worst inversion on its own'):e={k:R[w,k]-j.E for k in KS};r[w]=dict(error=j.op(e[.025]),grows_as_the_square=[j.op(e[.1])/j.op(e[.05]),j.op(e[.05])/j.op(e[.025])],very_long=j.op((4*e[.025]-e[.05])/3))
        out.append(r)
    return out
if __name__=='__main__':
    os.makedirs(ARG[1],exist_ok=True);M=sorted((m for g in j.groups.values() for m in g),key=lambda m:-m[0])
    with Pool(4) as p:A=sum(p.map(one,M,chunksize=1),[])
    json.dump(A,open(f'{HERE}/joint_audit.json','w'),indent=1);W=('joint','own','push joint, read own','lengths')
    for w in W:print(f'{w:24s} worst error at k=.025: {max(r[w]["error"] for r in A):.5f} | under 3%: {sum(r[w]["error"]<.03 for r in A)} of 48 | the error falls by, for half the wave number: {min(min(r[w]["grows_as_the_square"]) for r in A):.2f} to {max(max(r[w]["grows_as_the_square"]) for r in A):.2f} | very long waves, worst: {max(r[w]["very_long"] for r in A):.2e}')
    for r in A:
        if r['joint']['error']>.03:print(r['n'],r['seed'],r['axis'],'joint',round(r['joint']['error'],4),'flattest swapped',round(r['joint, flattest cell on its own']['error'],4),'worst inversion swapped',round(r['joint, worst inversion on its own']['error'],4),'own',round(r['own']['error'],4),'crossed',round(r['push joint, read own']['error'],5),'flattest',r['flattest'],'worst inv',r['worst_inversion'])
    print('worst check',max(r['check'] for r in A))
