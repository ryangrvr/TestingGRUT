"""The reviewer's seven places, rebuilt, and what mends them. For WHICH_CUT.md, sections 1 to 3. One and the same small world is cut in two ways. Does the outside notice, if both sides of a contact agree only on its size, or if they agree on its shape?
python seven_places.py     exact but for rounding, seconds"""
import numpy as np,itertools as it,math
PAIRS=list(it.combinations(range(5),2));TRI=list(it.combinations(range(5),3))
def one_cell(Q,eta):# how size times turn of one four-cell changes with its ten squared edges, twice; and how the square of the size of each contact changes with them. The formulas of real_time.py
    e=np.array([Q[b]-Q[a] for a,b in PAIRS]);sym=[(c,b) for c in range(4) for b in range(c,4)];B=np.linalg.inv(np.array([[u[c]*u[b]*(1 if c==b else 2) for c,b in sym] for u in e]));h=np.zeros((4,4,10))
    for k,(c,b) in enumerate(sym):h[c,b]=h[b,c]=B[k]
    vol=abs(np.linalg.det(Q[1:]-Q[0]))/24;g=np.linalg.inv(np.column_stack([Q,np.ones(5)]))[:4].T;w=g*eta;G=w@g.T;dG=-np.einsum('ia,abk,jb->ijk',w,h,w);H=np.zeros((10,10));A={}
    for i,j in PAIRS:
        o=[x for x in range(5) if x not in(i,j)];u=np.stack([Q[o[1]]-Q[o[0]],Q[o[2]]-Q[o[0]]]);q=(u*eta)@u.T;d=np.einsum('ia,abk,jb->ijk',u,h,u);ds=np.einsum('ij,ijk->k',np.linalg.inv(q),d);dt=dG[i,j]-.5*G[i,j]*(dG[i,i]/G[i,i]+dG[j,j]/G[j,j]);H+=6*vol*np.outer(ds,dt);A[tuple(o)]=np.linalg.det(q)*ds
    return (H+H.T)/2,A
def assemble(X,cells,eta,by):# all cells together, in the squared edges or in the squares of the sizes of contacts
    names=sorted({t for c in cells for t in it.combinations(sorted(c),2 if by=='shape' else 3)});ix={t:i for i,t in enumerate(names)};K=np.zeros((len(names),)*2)
    for c in cells:
        c=sorted(c);H,A=one_cell(X[c],eta)
        if by=='shape':I=[ix[c[a],c[b]] for a,b in PAIRS];K[np.ix_(I,I)]+=H
        else:J=np.array([A[t] for t in TRI]);R=np.linalg.inv(J);I=[ix[tuple(c[a] for a in t)] for t in TRI];K[np.ix_(I,I)]+=R.T@H@R
    return names,K
def outside(X,cells,eta,by):# what is inside is solved for. What the outside sees, always told in squared edges on the outside
    walls=[tuple(sorted(w)) for c in cells for w in it.combinations(sorted(c),4)];rim=[w for w in set(walls) if walls.count(w)==1];E=sorted({t for w in rim for t in it.combinations(w,2)});names,K=assemble(X,cells,eta,by);out={t for w in rim for t in it.combinations(w,2 if by=='shape' else 3)};O=[i for i,t in enumerate(names) if t in out];I=[i for i,t in enumerate(names) if t not in out]
    S=K[np.ix_(O,O)]-(K[np.ix_(O,I)]@np.linalg.pinv(K[np.ix_(I,I)],rcond=1e-10)@K[np.ix_(I,O)] if I else 0);T=[names[i] for i in O]
    if by=='shape':return E,S,len(I)
    J=np.zeros((len(T),len(E)));ie={e:i for i,e in enumerate(E)}
    for r,t in enumerate(T):
        a,b,c=t;u=np.stack([X[b]-X[a],X[c]-X[a]]);q=(u*eta)@u.T;adj=np.array([[q[1,1],-q[0,1]],[-q[1,0],q[0,0]]])# det of the products of its two edges
        J[r,ie[a,b]]+=adj[0,0]-.5*2*adj[0,1]*-1*0;d={(a,b):np.array([[1,.5],[.5,0]]),(a,c):np.array([[0,.5],[.5,1]]),(b,c):np.array([[0,-.5],[-.5,0]])}
        for e,m in d.items():J[r,ie[e]]=(adj*m).sum()
    return E,J.T@S@J,len(I)
def factor(X,eta):# the number of the last page of the one model: the six places' own, and the pattern it stands on
    a=np.array([(-1)**k*np.linalg.det(np.column_stack([np.ones(5),np.delete(X,k,0)]))/24 for k in range(6)]);D=np.linalg.det(np.column_stack([np.ones(6),X,(X*X*eta).sum(1)]));return a,D/(4608*np.abs(a).prod())
z=np.array([1,2,3,4.]);M=np.eye(4)-2*np.outer(z,z)/30;w,U=np.linalg.eigh(M);REAL=(w,U)# the reviewer's real time, seen along its own directions
P7=np.array([[1/6,1/2,5/6,1/6],[-1/3,-2/3,-2/3,0],[1,0,0,0],[0,1,0,0],[0,0,1,0],[0,0,0,1],[4/15,1,1/3,1/15]])
SIX=[tuple(j for j in range(6) if j!=k) for k in range(6)]
if __name__=='__main__':
    two=[SIX[0],SIX[1]];four=[SIX[k] for k in(2,3,4,5)];more=[(0,2,3,4,6),(0,2,3,5,6)]
    for nm,eta,Y in(('time like space',np.ones(4),P7),('real time',w,P7@U)):
        for by in('size','shape'):
            E,A,ia=outside(Y,two+more,eta,by);F,B,ib=outside(Y,four+more,eta,by);i,j=E.index((0,6)),E.index((2,6));d=B-A;s=np.linalg.svd(d,compute_uv=False);print(nm,'| both sides agree on',by,'| entry 06, 26: %.10f and %.10f'%(A[i,j],B[i,j]),'| outside edges',len(E),'solved inside',ia,ib,'| rank of the difference',int((s>1e-8*np.abs(A).max()).sum()),'size %.1e of %.1e'%(np.abs(d).max(),np.abs(A).max()))
