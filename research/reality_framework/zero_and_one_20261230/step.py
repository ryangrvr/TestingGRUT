"""Can a step from one place to the next be made of our own parts?   python step.py"""
import json
import numpy as np
from islands_table import table
r=np.random.default_rng(0);out={};n=32;S=table(n);k=np.arange(n);X=[]
for a in range(9):l=np.zeros((n,n));l[a^k,k]=S[a];X.append(np.block([[np.zeros((n,n)),-l.T],[l,np.zeros((n,n))]]))
E=np.eye(64)
def span(L):A=np.array([m.ravel() for m in L]);w,U=np.linalg.eigh(A@A.T);q=w>1e-9*w[-1];return [v.reshape(L[0].shape) for v in (U[:,q]/np.sqrt(w[q])).T@A]
def mean(m):
    for x in X:m=(m-x@m@x)/2
    return m
A=span([mean(r.normal(size=(64,64))) for _ in range(14)]);sy=span([m+m.T for m in A]);an=span([m-m.T for m in A])
print('ways to read numbers from two states that no change can alter: %d; %d are the same if the two are exchanged, %d get a minus'%(len(A),len(sy),len(an)))
i=np.linalg.multi_dot(X);T=span([a@b-b@a for a in A for b in A]);R=span([m-m.T for m in T]);s1=R[0]/np.sqrt(-(R[0]@R[0])[0,0])/2;q=R[1]-np.sum(R[1]*s1)/np.sum(s1*s1)*s1;s2=q/np.sqrt(-(q@q)[0,0])/2;Sp=[s1,s2,s1@s2-s2@s1];K=[i@s for s in Sp];W=[E]+[2*m for m in K];St=[i@m for m in W]
def vec(F):                                                      # do the four belong together as (t,x,y,z)?
    G=[]
    for g in Sp+K:
        L=np.array([[np.sum(p*(g.T@m+m@g))/64 for p in F] for m in F]);G.append(max(np.linalg.norm(g.T@m+m@g-sum(c*p for c,p in zip(row,F))) for m,row in zip(F,L)))
        eta=np.diag([1,-1,-1,-1.]);G.append(abs(L@eta+eta@L.T).max())
    return max(G)<1e-9
print('the four that stay the same (what a state says) go together like t,x,y,z: %s;  the four with a minus (how two states differ): %s'%(vec(W),vec(St)));out['ways']=[len(A),len(sy),len(an)]
rk=lambda psi:np.linalg.matrix_rank(np.array([psi@m for m in St]),tol=1e-9)
# one kind of matter with one spin is a state on the edge: project on it
P=(E+2*K[2])/2;v=r.normal(size=64);one=P@v;two=v;print('directions that a step can have: if all is in one and the same state of spin %d, if there are two different ones %d'%(rk(one),rk(two)));out['directions']=[int(rk(one)),int(rk(two))]
json.dump(out,open('step.json','w'),indent=1)
