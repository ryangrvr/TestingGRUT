"""Exact zero-point energy per site of the two tensor waves on a network whose sites are held still."""
import numpy as np
def bump(r,R):x=r/R;return np.where(x<1,(1-np.minimum(x,1))**4*(1+4*x),0)
def lap(y,L,t,w0,R):
    s=t/(2*2**.5);B=L*np.array([np.exp(s),np.exp(-s),1]);D=y[:,None]-y[None];D-=np.round(D);W=0
    for i in(-1,0,1):
        for j in(-1,0,1):
            for k in(-1,0,1):W=W+bump(np.sqrt((((D+[i,j,k])*B)**2).sum(-1)),R)*w0
    np.fill_diagonal(W,0);return np.diag(W.sum(1))-W
def lapw(y,L,t,w0,R):# the tensor wave exp(t cos(2 pi z) diag(1,-1,0)/sqrt2), distance with the metric at the midpoint
    D=y[:,None]-y[None];D-=np.round(D);W=0
    for k in(-1,0,1):
        Z=D[...,2]+k;q=np.exp(t/2**.5*np.cos(2*np.pi*(y[:,None,2]-Z/2)))
        for i in(-1,0,1):
            for j in(-1,0,1):W=W+bump(L*np.sqrt((D[...,0]+i)**2*q+(D[...,1]+j)**2/q+Z*Z),R)*w0
    W=(W+W.T)/2;np.fill_diagonal(W,0);return np.diag(W.sum(1))-W
def zerow(y,L,t,w0,R):return np.sqrt(np.maximum(np.linalg.eigvalsh(lapw(y,L,t,w0,R)),0)).sum()/len(y)
def zero(y,L,t,w0,R):return np.sqrt(np.maximum(np.linalg.eigvalsh(lap(y,L,t,w0,R)),0)).sum()/len(y)
def cubic(n):g=np.arange(n)/n;return np.stack(np.meshgrid(g,g,g,indexing='ij'),-1).reshape(-1,3)
