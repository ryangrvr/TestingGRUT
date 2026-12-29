"""Where does a loose end first enter? One cell, five pieces, ten walls. An end comes in through one piece and goes out through another. For THE_CHAIN.md, link 1. Exact but for rounding, seconds.    python ends_in_a_cell.py"""
import itertools as it,numpy as np,sys;sys.argv=['x']
from room_for_a_force import ways
P=list(it.combinations(range(5),2))
def amplitude(size,through=()):# all ways of the five pieces, with an extra half in the pieces the end goes through. Every wall is the zero of its two sides, and so is the line of the end
    T=[];names={};lab=iter('abcdefghijklmnopqrstuvwxyz')
    for p in P+(['end'] if through else []):names[p]=next(lab)
    sub=[]
    for a in range(5):
        J=[size[min(a,b),max(a,b)] for b in range(5) if b!=a];L=[names[min(a,b),max(a,b)] for b in range(5) if b!=a]
        if a in through:J=J+[1];L=L+[names['end']]
        if sum(J)%2:return 0.,'a piece cannot be zero'
        v,_=ways(J,0);d=v.shape[1]
        if d==0:return 0.,'a piece cannot be zero'
        t=v.T.reshape([d]+[j+1 for j in J])
        for k,b in enumerate([b for b in range(5) if b!=a]):
            if a>b:n=J[k]+1;e=np.zeros((n,n));e[np.arange(n),n-1-np.arange(n)]=(-1.)**np.arange(n);t=np.moveaxis(np.tensordot(e,t,(1,k+1)),0,k+1)
        if a in through and a==max(through):e=np.array([[0,1],[-1.,0]]);t=np.moveaxis(np.tensordot(e,t,(1,5)),0,5)
        T.append(t);sub.append('VWXYZ'[a]+''.join(L))
    y=np.einsum(','.join(sub)+'->VWXYZ',*T,optimize='greedy');return float(np.linalg.norm(y)),y.shape
if __name__=='__main__':
    one={p:1 for p in P};a=dict(one);a[0,1]=2;b=dict(one);b[0,2]=b[1,2]=2;c=dict(one);c[0,1]=2
    print('all walls one half, no end                              ',amplitude(one));print('one wall a half larger, no end                          ',amplitude(a))
    print('the same, and an end goes in at piece 0 and out at 1    ',amplitude(a,(0,1)));print('two walls larger, 02 and 12, end in at 0 and out at 1    ',amplitude(b,(0,1)));print('one wall larger, but the end goes in at 0 and out at 2   ',amplitude(a,(0,2)))
    n={}
    for z in it.product((0,1),repeat=10):
        odd=tuple(a for a in range(5) if sum(x for x,p in zip(z,P) if a in p)%2);n[odd]=n.get(odd,0)+1
    print('of the 1024 ways to have odd and even walls: pieces that are odd, how often',{k:v for k,v in sorted(n.items(),key=lambda q:(len(q[0]),q[0]))[:4]},'... always an even number of pieces:',all(len(k)%2==0 for k in n))
