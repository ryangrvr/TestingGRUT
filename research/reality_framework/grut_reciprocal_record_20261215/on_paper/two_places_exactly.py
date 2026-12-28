"""Two places as quantum things: one place at a turn, seen from the other. For MOVING_NEIGHBOURS.md, section 8. Is it fair to give a place a definite spot and a definite motion? Exact but for rounding, seconds.    python two_places_exactly.py
The law is that of moving_neighbours.py: motion k(k+2)/2M for each, and the cost of being alike for up to m halves. All together zero, so only the angle t between the two counts. The waves are sin((k+1)t), and k is how many halves each of the two has."""
import sys;sys.argv=['x','n'];import numpy as np,moving_neighbours as v
def study(M,m,start,energy,K=300):# M: how heavy. The two start 'start' apart and move towards each other with the energy that places have in the tests. Time until a free one would have met the other and gone on as far
    kick=-2*(energy/M)**.5;T=2*start/abs(kick);t=(np.arange(4*K)+.5)*np.pi/(4*K);k=np.arange(K);B=np.sin(np.outer(t,k+1))*np.sqrt(2/len(t));f=np.interp(np.cos(t),v.C,v.cost(m)[0]);H=np.diag(k*(k+2.)/M)+B.T@(f[:,None]*B);w,u=np.linalg.eigh(H)# two places, each with half the motion of the two together: k(k+2)/2M twice
    width=(1.2/abs(kick*M/2))**.5*start**.5;psi=np.exp(-(t-start)**2/(4*width**2)+1j*kick*M/2*t);c=B.T@psi;c=c/np.linalg.norm(c);out=[];x,p=start,kick
    for s in np.linspace(0,T,9):
        a=u@(np.exp(-1j*w*s)*(u.T@c));d=abs(B@a)**2;mean=(d*t).sum();out.append((round(float(np.degrees(mean)),0),round(float(np.degrees(((d*(t-mean)**2).sum())**.5)),0)))
    # the same with a definite spot and motion: the angle t, reduced mass M/2, cost f
    g=np.gradient(f,t);y=[];n=2000
    for i in range(9):
        y.append(round(float(np.degrees(x)),0))
        for _ in range(n//8):p-=np.interp(x,t,g)/(M/2)*T/n;x=x+p*T/n;x,p=(-x,-p) if x<0 else (2*np.pi-x,-p) if x>np.pi else (x,p)
    return dict(mass=M,halves=round(float((abs(c)**2*k).sum()),1),angle_and_spread=out,definite=y)
if __name__=='__main__':
    for M in(30,300,3000,30000):print(study(M,6,1.2,.3))
