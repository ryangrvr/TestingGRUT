"""Does gravity attract, if its strength comes from the parts?   python sign.py
Each kind of part is counted on a round four-sphere by its own exact tones; the part that goes with the curvature is read off."""
import json
import numpy as np
out={};l=np.arange(0,6000.)
heat={'without direction (Higgs)':lambda s:((2*l+3)*(l+1)*(l+2)/6*np.exp(-s*l*(l+3))).sum(),'matter, one hand':lambda s:-(8*(l+3)*(l+2)*(l+1)/6*np.exp(-s*(l+2)**2)).sum()/2,
'carrier':lambda s:((l*(l+3)*(2*l+3)/2*np.exp(-s*(l+1)*(l+2)))[1:]).sum()-((2*l+3)*(l+1)*(l+2)/6*np.exp(-s*l*(l+3))).sum()}
c={}
for k,h in heat.items():
    s=np.array([.002,.003,.004,.006]);y=np.array([h(x) for x in s])*6*s*s;p=np.polyfit(s,y,3)[::-1];c[k]=p[1]/12;print('%-28s states %+.3f   part with the curvature %+.4f = %+.3f sixths'%(k,p[0],p[1]/12,p[1]/2))
u=c['without direction (Higgs)'];N0,Nh,N1=[c[k]/u for k in c];out['weights']=[N0,Nh,N1]
print('so the strength goes with: Higgs numbers x %.2f + matter x %.2f + carriers x %.2f'%(N0,Nh,N1))
for f in range(1,6):
    v=4*N0+16*f*Nh+12*N1;w=4*0+16*f*Nh+12*N1;print('%d famil%s: %+.1f -> %s   (Higgs numbers that notice the curvature themselves: %+.1f)'%(f,'y' if f==1 else 'ies',v,'attracts' if v>.01 else 'repels',w));out['families %d'%f]=[v,w]
print('how many carriers may there be at most, so that it still attracts:',{f:max([n for n in range(0,60) if 4*N0+16*f*Nh+n*N1>.01]+[-1]) for f in(1,2,3,4)});out['most carriers']={str(f):max([n for n in range(0,60) if 4*N0+16*f*Nh+n*N1>.01]+[-1]) for f in(1,2,3,4)}
print('three families without the neutrinos that feel no force: %+.1f; with the second weak force: %+.1f; if carriers do not count, one family: %+.1f; if the six of space count like carriers, three families: %+.1f'%(4*N0+45*Nh+12*N1,4*N0+48*Nh+15*N1,4*N0+16*Nh,4*N0+48*Nh+18*N1))
v=4+48-48;print('three families: finest step = %.2f of the Planck length'%(np.sqrt(v/(12*np.pi))));out['finest']=float(np.sqrt(v/(12*np.pi)))
print('weight of empty space, states that push minus states that pull: one family %+d, three %+d'%(24+4-32,24+4-96));json.dump(out,open('sign.json','w'),indent=1)
