"""Forecast every gate contact without evolving spins: adiabatic flight times, real neighbours.

One number per path length enters, the ground-energy cost curve of its spins. Ripples left in the
spins are ignored, so individual late contacts are not expected to be right. Counts may be.
"""
import heapq,json
from pathlib import Path
import numpy as np
from scipy.integrate import quad
R=24
wrap=lambda z:(z+.5)%1-.5
def rule(tab,s,l,step=64):
    k,b=np.fromfile(f'{tab}/spin{s}_{R}_{step}_{l}',count=2*R*R).reshape(2,R,R)
    E=lambda y:np.linalg.eigvalsh(k+y*b)[0]/(2*s)
    ref=E(.125);u=E(1)-ref
    f=lambda x:1/np.sqrt(1/16+x/2-E(.5625+.4375*np.cos(.5*np.pi*(np.sqrt(1+8*x)-1)))+ref)
    d=quad(f,0,1,epsrel=1e-11)[0]/4-.5
    return dict(cost=float(u),delay=float(d),rest=float(np.sqrt(1-16*u)))
def part(r,matched=True):
    """Lower chamber length and extra half-width of its aperture. Matched: eighteen bounces and
    two loaded ramps then take exactly as long as they would with no spins on the path."""
    return (r['rest']*(1-2*r['delay'])/18,r['delay']) if matched else (1/18,0.)
def squares(core):
    n,raw=map(int,(core/'size').read_text().split()[:2]);e=np.fromfile(core/'edges',np.int32).reshape(-1,3)
    ports=-np.ones((n,6),int)
    for k,(i,j,d) in enumerate(e):ports[i,2*d]=k;ports[j,2*d+1]=k
    def step(i,k):
        p=ports[i,k];return (p,e[p,0 if k%2 else 1]) if p>=0 else (-1,-1)
    out=[]
    for i,j,d in e[raw:]:
        z=[]
        for k in range(6):
            if k//2==d:continue
            p,a=step(i,k)
            if p<0:continue
            q,b=step(j,k)
            if q<0:continue
            r,c=step(a,2*d)
            if r>=0 and c==b:z.append([x-raw for x in(p,q,r) if x>=raw])
        out.append(z)
    return out
def simulate(core,rules,parts,tmax,neighbours=True):
    A,_,origin,out=np.fromfile(core/'times').reshape(-1,4).T
    L=np.fromfile(core/'length',np.int32);T=6*A/np.sqrt(486);h=1/36;m=len(A)
    sq=squares(core) if neighbours else [[[]]]*m
    seated=np.ones(m,bool);trips=np.zeros(m,int);first=np.full(m,-1.);tripno=np.full(m,-1)
    ret=np.zeros(m,int);blocked=np.zeros(m,int);wasin=np.zeros(m,bool)
    heap=[(out[e],e,2) for e in range(m)];heapq.heapify(heap)  # kinds: 2 leave, 1 arrive high, 0 arrive low, -1 low bounce
    while heap:
        t,e,kind=heapq.heappop(heap)
        if t>tmax:break
        d=rules[L[e]]['delay'];ramp=T[e]*(.5+d)
        if kind==2:
            seated[e]=False;heapq.heappush(heap,(t+ramp,e,0));continue
        if kind==1:
            if abs(wrap((t-origin[e])/T[e]))<h:
                seated[e]=True;ret[e]=ret[e] or 1
                if wasin[e]:trips[e]+=1
                wasin[e]=False
                # The high chamber opens on the first bounce with the hand in place.
                p=wrap((t-origin[e])/T[e])
                for k in range(1,40):
                    if abs(wrap(p+k*37/18))<h:break
                heapq.heappush(heap,(t+k*37/18*T[e],e,2))
            else:
                ret[e]=ret[e] or -1
                if first[e]<0:first[e]=t;tripno[e]=trips[e]
                heapq.heappush(heap,(t+ramp,e,0))
            continue
        length,wide=parts[L[e]];p=wrap((t-origin[e])/T[e]+.5)
        hand=abs(p)<h+wide
        ok=hand and any(all(seated[x] for x in s) for s in sq[e]);blocked[e]+=hand and not ok
        if kind==0:
            wasin[e]=True  # the parent's count of trips needs only an arrival at the foot
            if ok:heapq.heappush(heap,(t+length/rules[L[e]]['rest']*T[e],e,-1))
            else:heapq.heappush(heap,(t+ramp,e,1))
        elif ok:heapq.heappush(heap,(t+ramp,e,1))
        else:heapq.heappush(heap,(t+length/rules[L[e]]['rest']*T[e],e,-1))
    return dict(first=first,tripno=tripno,trips=trips,ret=ret,blocked=blocked,legs=L,A=A)
