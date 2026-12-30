"""The reviewer's two predictions, checked: a tree of splits remembered in pairs, and a clock that reads facts against its own past.   python tree.py"""
import itertools,json
from fractions import Fraction as F
import numpy as np
from signed_tables import A8 as M
out={}
def prod(t):                                                  # amplitude tensor over the leaves of a bracketed product, last index = value
    if t==1:return np.eye(8)
    a,b=prod(t[0]),prod(t[1]);x=np.tensordot(a,M,(-1,0));k=x.ndim;x=np.tensordot(x,b,(k-2,b.ndim-1));return np.moveaxis(x,a.ndim-1,-1)
def state(t):p=prod(t)[...,0];return p/np.linalg.norm(p)
def pur(s,i,j):n=s.ndim;m=np.moveaxis(s,(i,j),(0,1)).reshape(64,-1);r=m@m.T;return float((r*r).sum())
fr=lambda x:str(F(x).limit_denominator(4096))
a,b=state(((1,1),1)),state((1,(1,1)));print('three leaves, both orders the same state:',np.allclose(a,b),'; pairs',{fr(pur(a,i,j)) for i,j in itertools.combinations(range(3),2)})
p=state(((1,1),(1,1)));q=state(((1,(1,1)),1));print('four leaves, the two ways of branching overlap by',fr(abs(float((p*q).sum()))),'(11/32)')
star=(((1,1),(1,1)),(1,1));path=((((((1,1),1),1),1)),1);out['star'],out['path']=[fr(sum(pur(state(t),i,j) for i,j in itertools.combinations(range(6),2))) for t in(star,path)]
s=state(star);one=max(abs(np.tensordot(s,s,([k for k in range(6) if k!=i],)*2)-np.eye(8)/8).max() for i in range(6));print('six leaves: each alone is completely random: %.0e; sum over pairs, star %s (165/256), path %s (639/1024)'%(one,out['star'],out['path']))
A_,B_=np.diag([1.,0]),np.diag([0,1.])
def clock(seq,al=.5):
    S=None;t=0;S=np.zeros((2,2));a,b,d=0.,0.,0
    x=np.array([1. if c=='A' else 0. for c in seq]);y=1-x;a,b=x[0],y[0]
    for n in range(2,len(x)+1):
        if a*b>1e-15:r=(a*b)**.5;t+=.5*(x[n-1]*r/a+y[n-1]*r/b)
        g=n**-al;a=(1-g)*a+g*x[n-1];b=(1-g)*b+g*y[n-1]
    return t
for m in(100,2000,20000):print('clock with memory, %6d facts: stay %.3f, travel and return %.3f'%(20*m,clock('AB'*(10*m))/m,clock(('A'*9+'B')*m+('B'*9+'A')*m)/m))
json.dump(out,open('tree.json','w'),indent=1)
