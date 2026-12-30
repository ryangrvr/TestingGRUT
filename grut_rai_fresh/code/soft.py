"""What if both sides of a wall agree on their shape only as well as the spread of a shape allows? The seven places again. For DO_SHAPES_AGREE.md, section 5. Each cell has its own ten edges. Sizes agree exactly. Shapes are compared by the overlap of the two sharpest states of the piece between them, which falls off as exp(-1/4 sum of size x (change of the wall's direction)^2). The turns count g times: exp(i g x size x turn).
python soft.py     seconds"""
import numpy as np,itertools as it
from seven_places import one_cell,PAIRS,TRI,P7,SIX,outside
TET=list(it.combinations(range(5),4));E4=list(it.combinations(range(4),2));T4=list(it.combinations(range(4),3))
def spread(Y):# four corners of a piece, in space. The quadratic form on changes of its six squared edges that tells two sharpest states apart. Changes of size are not to be put in
    e=Y[1:]-Y[0];B=np.linalg.pinv(np.array([[ (Y[b]-Y[a])[i]*(Y[b]-Y[a])[j]*(1 if i==j else 2) for i in range(3) for j in range(i,3)] for a,b in E4]));N=[];R=[]
    n=[];A=[]
    for t in T4:
        o=next(k for k in range(4) if k not in t);v=np.cross(Y[t[1]]-Y[t[0]],Y[t[2]]-Y[t[0]])/2;v=v if v@(Y[o]-Y[t[0]])<0 else -v;A.append(np.linalg.norm(v));n.append(v/np.linalg.norm(v))
    n=np.array(n);A=np.array(A);sym=[(i,j) for i in range(3) for j in range(i,3)];D=np.zeros((12,6))
    for k in range(6):
        h=np.zeros((3,3))
        for (i,j),x in zip(sym,B[:,k]):h[i,j]=h[j,i]=x
        d=-(n@h)/2;d=d-(d*n).sum(1)[:,None]*n;D[:,k]=(np.sqrt(A)[:,None]*d).ravel()# lengths change by h, corners by 1+h/2, walls' directions by the inverse
    rot=np.array([(np.sqrt(A)[:,None]*np.cross(w,n)).ravel() for w in np.eye(3)]).T;q,_=np.linalg.qr(rot);D=D-q@(q.T@D);return D.T@D/2# exp(-1/2 d.this.d)
def flat3(Q):e=Q[1:]-Q[0];q,r=np.linalg.qr(e.T);return np.vstack([np.zeros(3),(e@q)])# a piece in its own space
def turns(s):# sizes of the ten walls and turns at them, from the ten squared edges
    M=np.zeros((5,5))
    for (a,b),x in zip(PAIRS,s):M[a,b]=M[b,a]=x
    P=np.vstack([np.zeros(4),np.linalg.cholesky((M[0,1:,None]+M[0,None,1:]-M[1:,1:])/2)]);n=np.linalg.inv(np.column_stack([P,np.ones(5)]))[:4].T;A=[];T=[]
    for i,j in PAIRS:o=[k for k in range(5) if k not in(i,j)];u=np.stack([P[o[1]]-P[o[0]],P[o[2]]-P[o[0]]]);A.append(np.sqrt(np.linalg.det(u@u.T))/2);T.append(np.arccos(-n[i]@n[j]/np.linalg.norm(n[i])/np.linalg.norm(n[j])))
    return np.array(A),np.array(T)
def scale():# from the numbers of one_cell to size times turn itself, by differences on cells by chance
    out=[]
    for seed in(2,3,4):
        Q=np.random.default_rng(seed).normal(size=(5,4));H,_=one_cell(Q,np.ones(4));s=np.array([((Q[a]-Q[b])**2).sum() for a,b in PAIRS]);h=1e-5;d=[(np.array(turns(s+h*e))-np.array(turns(s-h*e)))/2/h for e in np.eye(10)];K=np.array([x[0] for x in d])@np.array([x[1] for x in d]).T;f=(K*H).sum()/(H*H).sum();out.append((f,abs(K-f*H).max()/abs(K).max()))
    return np.mean([o[0] for o in out]),max(o[1] for o in out)
def seen(X,cells,g,stiff=1.,F=None):# the exponent as the outside sees it, over g, in squared edges on the outside
    walls=[tuple(sorted(w)) for c in cells for w in it.combinations(sorted(c),4)];rim=sorted({w for w in walls if walls.count(w)==1});E=sorted({t for w in rim for t in it.combinations(w,2)});ie={e:i for i,e in enumerate(E)};nE=len(E);cells=[tuple(sorted(c)) for c in cells];N=10*len(cells);M=np.zeros((N+nE,)*2,complex);side={}
    for r,c in enumerate(cells):
        H,_=one_cell(X[list(c)],np.ones(4));M[10*r:10*r+10,10*r:10*r+10]+=1j*g*F*H
        for w in TET:side.setdefault(tuple(c[k] for k in w),[]).append([10*r+PAIRS.index(p) for p in it.combinations(w,2)])
    rows=[]
    for w,L in side.items():
        if w in rim:L=L+[[N+ie[p] for p in it.combinations(w,2)]]
        P=stiff*spread(flat3(X[list(w)]))
        for (u,su) in((L[0],1),(L[1],-1)):
            for (v,sv) in((L[0],1),(L[1],-1)):M[np.ix_(u,v)]-=su*sv*P
        for t in T4:# sizes agree
            u=X[[w[t[1]],w[t[2]]]]-X[w[t[0]]];q=u@u.T;d={(0,1):q[1,1]-q[0,1],(0,2):q[0,0]-q[0,1],(1,2):q[0,1]};row=np.zeros(N+nE)
            for (a,b),x in d.items():k=E4.index((t[a],t[b]));row[L[0][k]]+=x;row[L[1][k]]-=x
            rows.append(row/np.abs(row).max())
    R=np.array(rows);I=slice(0,N);O=slice(N,N+nE);u,s,vt=np.linalg.svd(R[:,I]);k=(s>1e-9*s[0]).sum();Z=vt[k:].T;part=-np.linalg.pinv(R[:,I],rcond=1e-9)@R[:,O]# what the sizes leave free, and what they fix
    K=M[I,I];a=Z.T@K@Z;b=Z.T@(K@part+M[I,O]);full=part.T@K@part+part.T@M[I,O]+M[O,I]@part+M[O,O];return E,(full-b.T@np.linalg.solve(a,b))/(1j*g*F)
if __name__=='__main__':
    F,off=scale();print('one_cell times %.6f is size times turn, off by %.0e'%(F,off))
    Y=np.array([[0,0,0],[1,1,0],[1,0,1],[0,1,1.]]);Y=Y/np.sqrt(3**.5/2);P=spread(Y);d=np.array([1,-1,0,0,-1,1.]);d=np.array([2,-1,-1,-1,-1,2.]);print('even piece, walls of size 1: what the spread says',d@P@d)
    two=[SIX[0],SIX[1]];four=[SIX[k] for k in(2,3,4,5)];more=[(0,2,3,4,6),(0,2,3,5,6)];E,A,_=outside(P7,two+more,np.ones(4),'shape')
    for g in(100,10,3,1,.3,.1,.03,.01,.001):
        for big in((1,) if g!=1 else (1,10)):
            Ea,a=seen(P7*big**.5,two+more,g,F=F);Eb,b=seen(P7*big**.5,four+more,g,F=F);a,b=a*big,b*big;print('g',g,'size x',big,'| cuts differ by %.2e'%(np.abs(a-b).max()/np.abs(A).max()),'| off from the law with one shape: %.2e, %.2e'%(np.abs(a-A).max()/np.abs(A).max(),np.abs(b-A).max()/np.abs(A).max()))
    for by in('size','shape'):
        a=outside(P7,two+more,np.ones(4),by)[1];b=outside(P7,four+more,np.ones(4),by)[1];print('limit,',by,'%.2e'%(np.abs(a-b).max()/np.abs(A).max()))
