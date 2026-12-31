"""3. All ties that two of our sixteen parts can have: which of them hold only between different families? Nothing is put in but the ten basic steps of the fourth look and that matter cannot be twice in one state.   python different_ties.py"""
import itertools as it,numpy as np
X,Y,Z,I=np.array([[0,1],[1,0]],complex),np.array([[0,-1j],[1j,0]]),np.diag([1.+0j,-1]),np.eye(2,dtype=complex);kr=lambda *q:__import__('functools').reduce(np.kron,q)
G=[]
for k in range(5):G+=[kr(*([Z]*k+[s]+[I]*(4-k))) for s in(X,Y)]
n=32;assert all(np.allclose(a@b+b@a,2*(i==j)*np.eye(n)) for i,a in enumerate(G) for j,b in enumerate(G));W=np.real(np.diag((-1j)**5*__import__('functools').reduce(np.matmul,G)));half=np.where(W>0)[0]                 # the 16 of one hand
B=__import__('functools').reduce(np.matmul,[g for g in G if np.allclose(g.imag,0)])                          # turns a change into its mirror: B G B^-1 = +- G^T
sg={np.round(np.real(np.trace(B@g@np.linalg.inv(B)@g.conj()))/n) for g in G};print('mirror table: one sign for all ten steps:',len(sg)==1)
S16=np.ix_(half,half);cnt={}
for k in(1,2,3,4,5):
    sym=anti=zero=0;V=[]
    for c in it.combinations(range(10),k):
        M=(B@__import__('functools').reduce(np.matmul,[G[i] for i in c]))[S16]
        if np.abs(M).max()<1e-9:zero+=1;continue
        V.append(M.ravel());sym+=np.allclose(M,M.T);anti+=np.allclose(M,-M.T)
    r=np.linalg.matrix_rank(np.array(V)) if V else 0;cnt[k]=(r,sym,anti);print('ties by %d steps: %3d different ones | the same if the two parts are exchanged: %3d, turned round: %3d%s'%(k,r,sym,anti,'' if V else '   (none: an even number leads back into the same half)'))
print('together %d = 16 x 16. Two parts of matter in the same state cannot be exchanged without a minus, and their spins already bring one:'%sum(v[0] for v in cnt.values()));print('   so a tie that stays the same may tie a family to itself, and one that is turned round ties only DIFFERENT families. Independent ties for N families, by 1 step: N(N+1)/2 = 1, 3, 6 ; by 3 steps: N(N-1)/2 = 0, 1, 3')
# which of them are of the Higgs kind: no color, weak doublet, charge 1/2 ? charges from the five commuting changes, color = first three pairs, weak and its twin = last two
J=[-.5j*G[2*k]@G[2*k+1] for k in range(5)];h=np.array([np.real(np.diag(j)) for j in J]).T[half];T3=lambda w:(w[3]+w[4])/2;T3r=lambda w:(w[3]-w[4])/2;BL=lambda w:-2*(w[0]+w[1]+w[2])/3
def content(k):                                                    # weights of the ties by k steps under color, weak, charge
    e=[tuple(s*(np.arange(5)==j)) for j in range(5) for s in(1,-1)];w=np.array(e);o={}
    for c in it.combinations(range(10),k):v=w[list(c)].sum(0);key=(v[0]-v[1],v[1]-v[2],T3(v),round(T3r(v)+BL(v)/2,3));o[key]=o.get(key,0)+1
    return o
for k in(1,3):
    o=content(k);f=lambda c,t,y:o.get((c[0],c[1],t,y),0)
    # count of (color single, weak doublet, y=1/2): weights at color (0,0), t=1/2 minus those that belong to colored ones: a color octet has two at (0,0) and one at (1,1)
    lead=f((0,0),.5,.5)-f((0,0),1.5,.5);octe=f((2,-1),.5,.5) or f((1,1),.5,.5);tr=0;print('ties by %d steps: relations of the Higgs kind (no color, weak doublet, charge 1/2): %d'%(k,lead-2*octe-tr))
# their four ties, up down electron neutrino: from the tables themselves. one: along a step of the last four ; three: that step times the pair 12+34+56 (color all alike), or times the other two of the last four
part={}
for i,w in enumerate(h):
    c=tuple(w[:3]);nm=('q' if abs(sum(c))<1 else 'l');part[i]=(nm,T3(w),T3r(w))
def four(M):                                                       # share of the table on ties of quarks and of light parts, for the neutral direction
    q=[M[i,j] for i in range(16) for j in range(16) if abs(M[i,j])>1e-9 and part[i][0]=='q' and part[i][1]!=0 and part[j][2]!=0];l=[M[i,j] for i in range(16) for j in range(16) if abs(M[i,j])>1e-9 and part[i][0]=='l' and part[i][1]!=0 and part[j][2]!=0];a=np.abs(q).mean();return np.round(np.abs(l).mean()/a,3),len(q),len(l)
A=(B@G[6]);C1=(B@G[7]@G[8]@G[9]);C2=(B@G[6]@(G[0]@G[1]+G[2]@G[3]+G[4]@G[5]))
for nm,M in(('one step',A),('three steps, first',C1),('three steps, second',C2)):
    m=M[S16];print('   %-20s light parts are tied %s times as strongly as quarks ; exchanged: %s'%(nm,four(m)[0],'the same' if np.allclose(m,m.T) else 'turned round' if np.allclose(m,-m.T) else 'mixed'))
q=C1[S16].ravel();p=C2[S16].ravel();print('   the two by three steps have nothing in common: %.0e'%abs(np.vdot(q,p)))
