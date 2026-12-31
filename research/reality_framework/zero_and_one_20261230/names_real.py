"""Does the tie by three steps come with the common i? With our own tables of the fourth look (second.py), 32 plain numbers.   python names_real.py"""
import io,contextlib,itertools as it,functools as ft,numpy as np
with contextlib.redirect_stdout(io.StringIO()):import second as s
G,N,V,Jm,par,E=s.G45,s.N,s.V,s.Jm,s.par,np.eye(32);r=np.random.default_rng(0);com=lambda a,b:abs(a@b-b@a).max()<1e-8;anti=lambda a,b:abs(a@b+b@a).max()<1e-8;mm=lambda l:ft.reduce(np.matmul,l)
def alone(S,n=3):                                                   # what all changes of a set leave alone
    A=np.vstack([np.kron(E,g)-np.kron(g.T,E) for g in(sum(z*g for z,g in zip(r.normal(size=len(S)),S)) for _ in range(n))]);w,v=np.linalg.eigh(A.T@A);return v[:,w<1e-8].T.reshape(-1,32,32)
C=alone(G);I=[q-np.trace(q)/32*E for q in C];I=max(I,key=np.linalg.norm);I=(I-I.T)/2;I/=np.sqrt(-(I@I)[0,0]);print('1. all 45 changes leave alone: %d things, 1 and one i (i x i = -1: %s)'%(len(C),np.allclose(I@I,-E)))
H=-Jm@I;print('   the sign of the twelve, seen as an i: kept by the twelve %s, by all 45 %s. The two are the same up to "moves or stays": %s'%(all(com(g,Jm) for g in N),all(com(g,Jm) for g in G),np.allclose(H@H,E) and abs(np.trace(H))<1e-9 and all(com(H,g) for g in N)))
def close(X,S,cap=600):                                             # everything that comes out of X if the changes S act on it, again and again
    B=np.zeros((0,1024));new=[x.ravel() for x in X]
    while new:
        add=[]
        for v in new:
            for _ in(0,1):v=v-B.T@(B@v)
            k=np.linalg.norm(v)
            if k>1e-7:B=np.vstack([B,v/k]);add.append(v/k)
        assert len(B)<cap;new=[(g@m-m@g).ravel() for m in(a.reshape(32,32) for a in add) for g in S] if add else []
        if len(new)>4000:q=np.array(new);new=[z@q for z in r.normal(size=(min(len(new),1024-len(B)),len(new)))]
    return B
has=lambda B,x:1-np.linalg.norm(x.ravel()-B.T@(B@x.ravel()))**2/np.linalg.norm(x)**2                                            # share of x that lies in the set
B1=close([par],G);st=[b.reshape(32,32) for b in B1];st=[m/np.sqrt(abs((m@m)[0,0])) for m in st];sq={round((m@m)[0,0]) for m in st}
print('2. the Higgs relation, if all 45 act on it: %d numbers. They are ten steps: each two of them turn round when exchanged: %s, squares %s'%(len(B1),all(anti(a,b) for a,b in it.combinations(st,2)),sq));print('   all ten one after the other give the i: %s'%any(np.allclose(mm(st),z*I) for z in(1,-1)))
T=mm(st[:3]);B3=close([T],G);print('3. the tie by three steps, if all 45 act on it: %d numbers'%len(B3))
rot=lambda k:mm(st[:k])
print('   i x (one step) is a tie by nine steps: %s ; share of it in the ten: %.0e'%(any(np.allclose(I@st[0],z*mm(st[1:])) for z in(1,-1)),abs(has(B1,I@st[0]))));print('   i x (three steps) is a tie by seven steps: %s ; share of it in the 120: %.0e'%(any(np.allclose(I@T,z*mm(st[3:])) for z in(1,-1)),abs(has(B3,I@T))));Tr=sum(z*b for z,b in zip(r.normal(size=len(B3)),B3)).reshape(32,32);print('   the same for any mixture of the 120: %.0e ; with the other i, the sign: %.2f of one step in the ten, %.2f of three steps in the 120'%(abs(has(B3,I@Tr)),has(B1,Jm@V[0]),has(B3,Jm@Tr)))
# only the twelve act: the pieces of the Higgs kind ------------------------------------------------------------------------------------------
def hom(B):                                                         # ways in which the four numbers of the Higgs relation occur in a set, under the twelve
    rows=[]
    for g in(sum(z*g for z,g in zip(r.normal(size=12),N)) for _ in range(3)):
        a=np.array([[np.sum(v*(g@w-w@g)) for w in V] for v in V]);b=np.array([(g@m.reshape(32,32)-m.reshape(32,32)@g).ravel()@B.T for m in B]).T;rows.append(np.kron(a.T,np.eye(len(B)))-np.kron(np.eye(4),b))
    M=np.vstack(rows);w,v=np.linalg.eigh(M.T@M);return v[:,w<1e-8].T.reshape(-1,4,len(B))
h1,h3=hom(B1),hom(B3);print('4. relations of the Higgs kind: %d in the ten, %d in the 120'%(len(h1)//2,len(h3)//2))
# the six kinds: what the twelve leave alone separates them. color yes/no, moves/stays, charge y
y=s.y;c2=-sum(k@k for k in s.span(s.col));K=c2*7+(-Jm@y)*1.234+H*.311;ev,U=np.linalg.eigh((K+K.T)/2);grp=[];[grp[-1].append(i) if grp and abs(ev[i]-ev[grp[-1][0]])<1e-6 else grp.append([i]) for i in range(32)]
nm={}
for g in grp:
    q=U[:,g];n=len(g);yy=round(float(np.trace(q.T@(-Jm@y)@q)/n),3);col=n in(12,6);nm[{(12):'Q',(4):'L'}.get(n) or ('u' if col and abs(yy)>.5 else 'd' if col else 'n' if abs(yy)<1e-6 else 'e')]=q
touch=lambda X:{a+b:round(float(np.linalg.norm(nm[a].T@X@nm[b])/np.sqrt(3 if a=='Q' else 1)),4) for a,b in('Qu','Qd','Le','Ln')}
one=sum(z*v for z,v in zip(r.normal(size=4),V));print('5. what a relation touches, per color. The Higgs relation: %s'%touch(one));ap={}
for k in range(3):
    z=np.einsum('kab,k,a->b',h3,r.normal(size=len(h3)),r.normal(size=4));X=(z@B3).reshape(32,32);ap[k]=touch(X/np.linalg.norm(X)*np.linalg.norm(one));print('   three steps, plain numbers, at random:   %s'%ap[k])
def pieces(h,B):                                                    # an orthonormal set of the Higgs-kind ties
    q=np.array([(x[a]@B) for x in h for a in range(4)]);u,s_,v=np.linalg.svd(q,full_matrices=False);return [z.reshape(32,32) for z in v[s_>1e-8]]
def spare(S,kinds):                                                 # how many independent mixtures leave these kinds alone
    M=np.array([np.concatenate([(nm[a].T@X@nm[b]).ravel() for a,b in kinds]) for X in S]).T;w=np.linalg.svd(M,compute_uv=False);return len(S)-int((w>1e-8).sum())
P1,P3=pieces(h1,B1),pieces(h3,B3);iP=lambda S:S+[I@X for X in S];print('   numbers in all: Higgs relation %d, three steps %d'%(len(P1),len(P3)))
for nm_,k in(('d and e',('Qd','Le')),('e',('Le',)),('n',('Ln',)),('e and n',('Le','Ln')),('d',('Qd',)),('u',('Qu',))):print('   mixtures that leave %-8s alone: Higgs relation %d, with the i %d ; three steps %d, with the i %d   (4 = one relation)'%(nm_,spare(P1,k),spare(iP(P1),k),spare(P3,k),spare(iP(P3),k)))
def without(S,k):M=np.array([np.concatenate([(nm[a].T@X@nm[b]).ravel() for a,b in k]) for X in S]).T;u,w,v=np.linalg.svd(M);z=r.normal(size=(v[len(w[w>1e-8]):]).shape[0])@v[len(w[w>1e-8]):];X=sum(c*x for c,x in zip(z,S));return X/np.linalg.norm(X)
for k in('Le','Ln'):q=touch(without(P3,(k,)));f=max(q.values());print('   the one that leaves %s alone touches: %s'%(k,{a:round((b/f)**2,3) for a,b in q.items()}))
# families: mixing by plain numbers, or with the i -----------------------------------------------------------------------------------------------
def famset(odd,F0,mixes,same):                                      # odd ties x family table; mixes: (table, with i?) ; i x tie counts as a second kind of tie. returns how many (tie kind, family table) come out
    B=np.zeros((0,2*9));new=[np.concatenate([F0.ravel(),0*F0.ravel()])]
    while new:
        v=new.pop();v=v-B.T@(B@v);v=v-B.T@(B@v)
        if np.linalg.norm(v)<1e-8:continue
        v/=np.linalg.norm(v);B=np.vstack([B,v]);a,b=v[:9].reshape(3,3),v[9:].reshape(3,3)
        for m,w in mixes:                                           # plain: [m, F] ; with i: i m acts from the left and comes back turned round, so {m, F} on the other kind of tie
            if not w:new.append(np.concatenate([(m@a-a@m).ravel(),(m@b-b@m).ravel()]))
            else:new.append(np.concatenate([-(m@b+b@m).ravel(),(m@a+a@m).ravel()]))
    return len(B)
R=[np.array(q,float) for q in([[0,1,0],[-1,0,0],[0,0,0]],[[0,0,1],[0,0,0],[-1,0,0]],[[0,0,0],[0,0,1],[0,-1,0]])];Sy=[np.diag([1.,-1,0]),np.diag([0,1.,-1])]+[abs(q) for q in R];plain=[(m,False) for m in R];full=plain+[(m,True) for m in Sy];A0=R[0]
# check that the i really passes to the other side with a minus
print('6. the i turns round when it passes a tie: one step %s, three steps %s'%(anti(I,st[0]),anti(I,Tr)));a,b=famset(1,np.eye(3),plain,1),famset(3,A0,plain,0);c,d=famset(1,np.eye(3),full,1),famset(3,A0,full,0)
print('   families mixed by plain numbers:  Higgs relation x family tables that come out: %d (= one Higgs relation) ; three steps: %d (= the three pairs)'%(a,b));print('   families mixed with the i as well: Higgs relation x family tables that come out: %d (= twelve Higgs relations) ; three steps: %d (= three pairs, and the same with i)'%(c,d));print('   mixings with the i that leave the one Higgs relation as it is: %d of %d'%(sum(np.allclose(m@np.eye(3)+np.eye(3)@m,0) for m in Sy),len(Sy)))
Nn=alone(N,4);print('7. what the twelve alone leave alone: %d numbers for one family, against %d for all 45. So as far as the forces go, each kind can be mixed by itself, and only the Higgs relation says which L and which e belong to one family'%(len(Nn),len(C)))
