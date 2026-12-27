"""Which single cell is behind each miss of issue 36? Every cell in turn goes over from the joint reading to its own. For KINDS_OF_MATTER.md.    python joint_which.py      a minute; writes joint_which.json"""
import sys,os,json;sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)));import joint_audit as A,numpy as np;j=A.j;from scipy import sparse,linalg
OUT=[]
for m,ax in(((14,11502),1),((17,9704),0),((17,9704),1),((22,13105),0),((22,13105),1)):
    o=j.Mesh(*m);j.rebuild(o);(val,ds,rows,cols),_=j.stencil(o);f=A.flat(o);n,z,T=j.direction(A.AX[ax]);k=.025;q=n*k;Hl,Dl,I,pe,_=o.matrices(q,'length');H,D,F,p,_=o.matrices(q,'area');Jl=o.source(q,T,'length',I,pe);M=sparse.coo_matrix((val*np.exp(1j*(ds@q)),(rows,cols)),shape=(len(o.v),len(o.faces))).tocsc();J=M.conj().T@Jl;N=len(o.V);ph=j.moments(o.Q@q);Md=M.conj().T.toarray();d=[]
    for c in range(N):h=np.einsum('eij,pij->ep',o.h[c],T)*o.V[c]*ph[c];b=np.zeros_like(J);np.add.at(b,F[c],(o.inv[c].T@h)*np.conj(p[c])[:,None]);d.append(Md[:,I[c]]@(h*np.conj(pe[c])[:,None])-b)
    x,_=j.solveq(H,D,np.hstack([J]+d));g=k*k/(4*o.vol);R=J.conj().T@x[:,:6]*g;e=[]
    for c in range(N):y=x[:,6+6*c:12+6*c];a=J.conj().T@y*g;e.append(j.op(R-a-a.conj().T+d[c].conj().T@y*g-j.E))
    e=np.array(e);i=np.argsort(e)[:4];OUT.append(dict(mesh=m,axis=ax,error=float(j.op(R-j.E)),best=[dict(cell=int(c),error_after=float(e[c]),how_flat=int((f<f[c]).sum())+1,cells=N,how_bad_an_inversion=int((np.linalg.cond(o.J)>np.linalg.cond(o.J)[c]).sum())+1) for c in i[:2]]));print(OUT[-1])
json.dump(OUT,open(f'{A.HERE}/joint_which.json','w'),indent=1)
