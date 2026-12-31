"""Can the strengths of the forces come from the parts alone?   python strength.py
A = 1/strength. One loop. L = length of a range of energies, in powers of e."""
import json
import numpy as np
out={};MZ=91.19;al=1/127.95;s2=.2312;A2,A3=s2/al,1/.118;MP=1.22e19;pi=np.pi
step=lambda F:MP*np.sqrt(12*pi/(16*F));LG=lambda F:np.log(step(F)/MZ)
L=LG(3);need=3*A2-2*A3;most=4.5*L/2/pi;print('1. the review: three weak minus two strong, in which the carriers drop out');print('   measured %.5f, at most %.5f, missing %.5f'%(need,most,need-most));out['review']=[need,most,need-most]
r=np.random.default_rng(0);print('   it drops out indeed:',all(abs(3*(4*a+b/6-22/3*c)-2*(4*a-11*c)-(4*a+b/2))<1e-9 for a,b,c in r.normal(size=(50,3))))
g=np.log(np.geomspace(1,1e3,7));w=[.5*np.log(1+(step(3)/MZ)**2)];
for p in(1,2,4,8):                                               # smooth ends of the range, all with the same strength of gravity
    x=np.geomspace(MZ**2,1e6*step(3)**2,400001);f=np.exp(-(x/step(3)**2)**p);z=np.trapezoid(f,x);f=np.exp(-(x*z/step(3)**4)**p);w.append(.5*np.trapezoid(f/x,x))
print('   longest range for any smooth end: %.5f, others tried %s, sharp end %.5f'%(w[0],np.round(w[1:],3).tolist(),L))
MU=MZ*np.exp((A2-A3)*12*pi/23);AU=A3+7/2/pi*np.log(MU/MZ);print('   weak and strong meet at %.4e GeV with %.3f; the step of gravity is %.1f times higher, there they differ by %.3f'%(MU,AU,step(3)/MU,A2-A3-23/12/pi*L));out['meet']=[MU,AU,step(3)/MU]
print('2. each force by itself, with a range of its own for its carriers')
m2=(4+1/6)*L/2/pi;m3=4*L/2/pi;lv=(m3-A3)*2*pi/11;print('   weak: at most %.2f without any carriers at all, measured %.2f -> short by %.2f;  strong: at most %.2f, measured %.2f -> its carriers may count over %.1f of %.1f powers of e'%(m2,A2,A2-m2,m3,A3,lv,L));out['each']=[m2,A2,m3,A3]
print('3. what else is there in GRUT that could give a strength?');one=2/(3*pi)                               # each state counted once at the finest step, per family: A = 2F/(3 pi)
rows={'matter, over the whole range, three families':most,'matter, over the whole range, our one family':(4/3+.5)*LG(1)/2/pi,'every state counted once at the finest step, three families':3*one,'the same with matter and opposite matter, both hands, all four numbers (spectral action)':12*one,'the four numbers of the Higgs (already in the first line)':.5*L/2/pi,'the six turnings and speeds of space (they carry no charge)':0.,'the carriers (they drop out; by themselves they make it less)':0.}
for k,v in rows.items():print('   %-88s %6.2f'%(k,v));out[k]=v
tot=most+12*one;print('   all together at most %.2f of %.2f; missing %.2f'%(tot,need,need-tot));out['total']=[tot,need]
F=next(F for F in range(1,40) if (4*F/3+.5)*LG(F)/2/pi>=need);print('   families that would be needed: %d'%F);out['families']=F
print('4. how strong would the forces be if every state counts once: 1/strength %.2f to %.2f; measured there: about %.0f'%(3*one,12*one,AU));json.dump(out,open('strength.json','w'),indent=1)
