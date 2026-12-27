"""Which smallest step is allowed if a step does not know which of its five cells came first? For LAW_OF_STEPS.md.    python five_alike.py      seconds; writes five_alike.json"""
import os,json,itertools
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__));eps=np.array([[0,1],[-1,0]])/2**.5
a=np.einsum('ab,cd->abcd',eps,eps);b=np.einsum('ac,bd->abcd',eps,eps);b=2*b-a;C=np.stack([a/np.linalg.norm(a),b/np.linalg.norm(b)],-1);one=C.reshape(16,2);assert np.allclose(one.T@one,np.eye(2))
rk=lambda M:int(np.linalg.matrix_rank(M,1e-9));R={}
def step(cells=range(5)):# all ten contacts of a four-cell closed: a number for each state of its five cells. Cell i misses corner i, its walls miss i and j
    let=iter('abcdefghijklmnopqrstuvwxyzABCDEFGH');L={};terms=[];ops=[]
    for i in range(5):
        s=''
        for j in range(5):
            if j!=i:L[i,j]=next(let);s+=L[i,j]
        k=next(let);terms.append((s,k));ops.append(C)
    e=[L[i,j]+L[j,i] for i in range(5) for j in range(i+1,5)];return np.einsum(','.join([s+k for s,k in terms]+e)+'->'+''.join(k for _,k in terms),*ops,*[eps]*10,optimize=True)
T=step();even=lambda p:sum(p[i]>p[j] for i in range(5) for j in range(i+1,5))%2==0
def rename(p):# what giving the corners other names does to the 32 states of the five cells
    M=np.zeros((32,32));t=[]
    for i in range(5):old=[j for j in range(5) if j!=i];new=[j for j in range(5) if j!=p[i]];ax=[old.index(p.index(n)) for n in new];t.append(one.T@C.transpose(ax+[4]).reshape(16,2))
    for x in itertools.product((0,1),repeat=5):
        for y in itertools.product((0,1),repeat=5):M[int(''.join(map(str,[y[p.index(i)] for i in range(5)])),2),int(''.join(map(str,x)),2)]=np.prod([t[i][y[i],x[i]] for i in range(5)])
    return M
G=[(p,rename(p)) for p in map(list,itertools.permutations(range(5)))];v=T.ravel();ch=[float(v@M@v/(v@v)) for p,M in G];R['closing all ten contacts: only a sign under every renaming']=bool(all(np.allclose(M@v,c*v) for (p,M),c in zip(G,ch)));R['its sign under even and odd renamings']=[sorted({round(c) for (p,_),c in zip(G,ch) if even(p)==z}) for z in(True,False)]
PA=sum(M for p,M in G if even(p))/60;PS=sum(M*c for (p,M),c in zip(G,ch))/120;R['steps that treat all five cells alike']=dict(all_possible=32,turned=rk(PA),mirrored_as_well=rk(PS))
# the two cells before are 3 and 4 (they miss corner 3 or 4), the three after are 0, 1, 2
sg=np.zeros((8,4))
def split(M):return M.reshape(8,4)# new by old
H=split(T);g=np.linalg.eigvalsh(H.T@H);R['two to three from closing all contacts, strengths']=[float(round(x*18/g.max(),9)) for x in g];R['the same, one over the eigenvalues']=[float(round(1/x,6)) for x in g]
u,s,w=np.linalg.svd(H,full_matrices=False)
def outside():# old and new as seen from the six outer walls, in the same names
    L={(i,j):c for (i,j),c in zip([(i,j) for i in range(5) for j in range(5) if i!=j],'abcdefghijklmnopqrstuvwxyz')};t=lambda i:''.join(L[i,j] for j in range(5) if j!=i);o=lambda S,N:''.join(L[(i,j) if i in S else (j,i)] for i in N for j in S) if False else None
    outer=[(i,j) for i in(0,1,2) for j in(3,4)];nw=','.join(t(i)+'xyz'[i] for i in(0,1,2))+','+','.join(L[i,j]+L[j,i] for i,j in((0,1),(0,2),(1,2)))+'->'+''.join(L[i,j] for i,j in outer)+'xyz';od=','.join(t(i)+'xyz'[i-3] for i in(3,4))+','+L[3,4]+L[4,3]+'->'+''.join(L[j,i] for i,j in outer)+'xy';B=np.einsum(nw,C,C,C,eps,eps,eps).reshape(64,8);A=np.einsum(od,C,C,eps).reshape(64,4);E=np.array([[1.]])
    for _ in range(6):E=np.kron(E,eps*2**.5)
    return E@A,B
A,B=outside();F=np.linalg.pinv(B)@A;R['same step from the reviewer\'s A and B']=bool(np.allclose(abs((B.T@A).ravel()@v)/np.linalg.norm(B.T@A)/np.linalg.norm(v),1));f=np.linalg.eigvalsh(F.T@F);R['reviewer F, eigenvalues']=[round(float(x),9) for x in f];part=lambda M,P:float(np.linalg.norm(P@M.ravel())**2/np.linalg.norm(M)**2);R['share of each step that treats the five cells alike']=dict(closing_all_contacts=part(H,PS),reviewer_F=part(F,PS))
K=np.linalg.svd(B)[2][5:].T
# the step that treats all five alike and loses nothing: exact, and found by looking for it
v0=v/np.linalg.norm(v);U=np.linalg.svd(PS)[0][:,:2];v1=U@(U.T@np.random.default_rng(0).normal(size=32));v1-=v0*(v0@v1);v1/=np.linalg.norm(v1);x=np.arccos(3/14**.5)
def lossless(P):return bool(all(np.allclose(np.linalg.svd(np.moveaxis(P,c,range(r)).reshape(2**r,-1),compute_uv=False)**2,1/2**r) for r in(1,2) for c in itertools.combinations(range(5),r)))
P={s:(np.cos(x)*v0+np.sin(x)*np.exp(1j*s*np.arccos(32**.5/9))*v1).reshape((2,)*5) for s in(1,-1)};q=abs(np.array([lossless(((np.cos(y)*v0+np.sin(y)*np.exp(1j*z)*v1)).reshape((2,)*5)) for y in np.linspace(0,np.pi,181) for z in np.linspace(0,2*np.pi,361)])).sum()
R['a step that treats all five alike and loses nothing']=dict(exists=lossless(P[1]),and_its_reverse_in_time=lossless(P[-1]),any_other_on_a_fine_grid=int(q),share_of_closing_all_contacts='9/14')
# can a step that treats all five alike leave the outside as it was, B M = c A? Unknowns: the step and c
def can(proj):
    b=np.linalg.svd(proj)[0][:,:rk(proj)];rows=np.column_stack([np.array([(B@b[:,i].reshape(8,4)).ravel() for i in range(b.shape[1])]).T,-A.ravel()]);s=np.linalg.svd(rows,compute_uv=False);return bool(s[-1]<1e-9)
R['can a step treat all five alike and leave the outside as it was']=dict(turned=can(PA),mirrored_as_well=can(PS))
like=lambda M:float(abs(np.vdot(A,B@M))/np.linalg.norm(A)/np.linalg.norm(B@M));R['how alike the outside looks before and after']=dict(closing_all_contacts=like(H),lossless_and_alike=like(P[1].reshape(8,4)),reviewer_F=like(F))
# two histories from the same space to the same space, three steps each: does the order matter?
def world(top):# the six four-cells of a five-cell; one history is the three that miss a corner in top. The state of a cell is shared by the two four-cells on it
    names={};let=iter('abcdefghijklmnopqrstuvwxyz');t=[]
    for a_ in range(6):
        s=''
        for b_ in range(6):
            if b_!=a_:k=(min(a_,b_),max(a_,b_));names.setdefault(k,None);names[k]=names[k] or next(let);s+=names[k]
        t.append(s)
    out=''.join(names[min(i,j),max(i,j)] for i in(0,1,2) for j in(3,4,5));return np.einsum(','.join(t[i] for i in top)+'->'+out,T,T,T,optimize=True).ravel()
w1=world((0,1,2));w2=world((3,4,5));T0,T=T,P[1];y1=world((0,1,2));y2=world((3,4,5));T=T0;R['the same for the lossless step']=float(abs(np.vdot(y1,y2))/np.linalg.norm(y1)/np.linalg.norm(y2));R['two histories of three steps with the same beginning and end']=dict(likeness=float(w1@w2/np.linalg.norm(w1)/np.linalg.norm(w2)),strength_ratio=float(np.linalg.norm(w1)/np.linalg.norm(w2)),states=512,nonzero=[int((abs(w)>1e-12).sum()) for w in(w1,w2)])
R['every difference in one cell is seen by the next step with a neighbour']=bool(s.min()>1e-9);R['the unseen states are never made or undone by closing the contacts']=bool(np.allclose(K.T@H,0) or np.allclose(H.T@K,0))
json.dump(R,open(f'{HERE}/five_alike.json','w'),indent=1);print(json.dumps(R,indent=1))
