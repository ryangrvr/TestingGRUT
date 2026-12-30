"""Disorder comes in and becomes organized, and space expands. O is what has been organized, S = S0 + O the entropy of the outside, N counts the steps of growth.
Law: dO/dN = g O^k. k is how many have to meet for new order to arise.   python law.py
Pattern: strength 2/S', color 1 - S''/S', ripples 8 S'/S. n is the number of steps that were still to come when our waves crossed the edge."""
import json
import numpy as np
A=2.1e-9;data={'sky alone':(.9682,.0032),'with galaxies':(.9728,.0029)}
def run(k,s):                                              # s = S0 in units of what is organized when one step is left
    n=55.
    for _ in range(60):                                    # n from the history of the world: Planck 2018 (1807.06211) eq. 47, k = 0.05/Mpc, prompt end of the burst
        q=1/(k-1);O=n**-q;d=q*n**(-q-1);S=s+O;r=8*d/S;V=1.5*np.pi**2*A*r
        m=np.linspace(1e-3,3,300001);e=q*m**(-q-1)/(2*(s+m**-q));end=m[np.argmin(abs(e-1))];Ve=V*S/(s+end**-q)*2/3*1.5
        n=67-np.log(.05/(67.66/299792.458))+.25*np.log(V*V/Ve)-np.log(1000)/12+end
    return dict(steps=n,color=1-(1+q)/n,ripples=r,unit=A*d/2,entropy_then=2*S/(A*d))   # unit: g-like scale fixed by the strength
out={}
for k in(2,3,4,20):
    for s in(0,1):
        w=run(k,s);off={a:(w['color']-m)/e for a,(m,e) in data.items()};out[f'{k} meet, S0={s}']=dict(w,**off)
        print(k,'meet, S0 =',s,' steps %.1f color %.4f ripples %.4f entropy then %.1e'%(w['steps'],w['color'],w['ripples'],w['entropy_then']),{a:round(float(b),1) for a,b in off.items()})
for n in(45,50,55):print('two meet, slower end of the burst, n =',n,'color',round(1-2/n,4),'ripples',round(8/(n*n*(1+1/n)),4))
json.dump(out,open('law.json','w'),indent=1)
