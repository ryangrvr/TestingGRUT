"""Is there anything in our space of states that geometry does not see? For THE_CHAIN.md, link 2. Exact but for rounding.
python room_for_a_force.py    half a minute"""
import sys,os,itertools as it,math;sys.argv=['x'];import numpy as np
from one_model import spin
def ways(J,out):# all ways in which walls of J[0], J[1], ... halves add up to a rest of `out` halves (nought: nothing is left. one: a loose end). Returned: for the highest state of the rest, a basis of the ways, and the arrows of all walls
    n=[j+1 for j in J];S=[]
    for i,j in enumerate(J):S.append([np.kron(np.kron(np.eye(int(np.prod(n[:i]))),s),np.eye(int(np.prod(n[i+1:])))) for s in spin(j)])
    T=[sum(S[i][a] for i in range(len(J))) for a in range(3)];Q=sum(t@t for t in T);w,v=np.linalg.eigh(Q+1e-3*T[2]);k=abs(w-(out/2*(out/2+1)+1e-3*out/2))<1e-7;return v[:,k],S
def seen(J,out):# the products of the arrows of any two walls, as the ways see them
    v,S=ways(J,out);return [v.conj().T@sum(S[a][k]@S[b][k] for k in range(3))@v for a,b in it.combinations(range(len(J)),2)],v.shape[1]
def unseen(ops,d):# how many independent things commute with all of these. One: only the number itself, and nothing is hidden
    if d==0:return 0
    I=np.eye(d);A=np.vstack([np.kron(I,o)-np.kron(o.T,I) for o in ops]);return int((np.linalg.svd(A,compute_uv=False)<1e-8).sum()) if len(A)>=d*d else d*d
if __name__=='__main__':
    L=[]
    for k in(3,4,5):
        for J in it.combinations_with_replacement(range(1,5 if k<5 else 3),k):
            for out in(0,1,2):
                if (sum(J)-out)%2 or np.prod([j+1 for j in J])>700:continue
                o,d=seen(J,out)
                if d>=2:L.append((J,out,d,unseen(o,d)))
    print('cases with two ways or more',len(L),'| most ways',max(l[2] for l in L),'| hidden things besides the number itself, at most',max(l[3] for l in L)-1);print('   by rest:',{r:(sum(l[1]==r for l in L),max(l[3] for l in L if l[1]==r)) for r in(0,1,2)})
    o,d=seen((1,1,1,2),1);print('the three ways of 1/2, 1/2, 1/2, 1 with one end: ways',d,'hidden',unseen(o,d)-1);X={p:x for p,x in zip(it.combinations(range(4),2),o)};Q=lambda i:.75*2*np.eye(d)-X[i,3]@X[i,3]-X[i,3];s=[Q(i) for i in range(3)];w,u=np.linalg.eigh(sum(s));h=(u*w**-.5)@u.conj().T;print('   and if only the three shares on wall 4 are looked at: hidden',unseen([h@q@h for q in s],d)-1)
    o,d=seen((2,2,2,2),0);two=[np.kron(x,np.eye(2)) for x in o];print('control: the same with a label that takes two values and that no wall sees: hidden',unseen(two,2*d)-1)
