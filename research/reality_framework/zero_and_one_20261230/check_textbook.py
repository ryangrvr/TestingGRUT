"""Every number in the textbook that a reader can work out by hand, and those behind its boxes.   python check_textbook.py"""
import json
import numpy as np
r=np.random.default_rng(1)
def conj(a):b=-a;b[0]=a[0];return b
def mul(a,b,g=-1):
    n=len(a)//2
    if n==0:return a*b
    p,q,c,d=a[:n],a[n:],b[:n],b[n:];return np.concatenate([mul(p,c)+g*mul(conj(d),q),mul(d,p)+mul(q,conj(c))])
e=lambda k,n:np.eye(n)[k]
print('1. with a plus: (1+s)(1-s) =',mul(np.array([1.,1.]),np.array([1.,-1.]),+1));
for n in(2,4,8,16):
    a,b=r.normal(size=(2,n));print('   %2d parts: size of a product / product of sizes = %.4f'%(n,np.linalg.norm(mul(a,b))/np.linalg.norm(a)/np.linalg.norm(b)))
pairs=[(i,j,k,l,s) for i in range(1,8) for j in range(9,16) for k in range(i+1,8) for l in range(9,16) for s in(1,-1) if not mul(e(i,16)+e(j,16),e(k,16)+s*e(l,16)).any()];print('   two somethings that give nothing with 16 parts:',len(pairs),'of this simple kind, first (e%d+e%d)(e%d%se%d)'%(*pairs[0][:3],'+' if pairs[0][4]>0 else '-',pairs[0][3]))
T=[-.5,-.5,.5,.5];B=[-1,1/3,-1,1/3];print('2. charges',[round(a+b/2,3) for a,b in zip(T,B)],'sum with three colors',round(sum((a+b/2)*c for a,b,c in zip(T,B,(1,3,1,3))),9))
mv=[(-.5,2,1),(1/6,2,3)];st=[(-1,1,1),(0,1,1),(-1/3,1,3),(2/3,1,3)];s=lambda f:round(sum(f(y)*a*b for y,a,b in mv)-sum(f(y)*a*b for y,a,b in st),9)
print('   what moves against what stays: sum of y %g, of y^3 %g; weak: %g; color: %g'%(s(lambda y:y),s(lambda y:y**3),round(3*mv[1][0]+mv[0][0],9),round(2*mv[1][0]-st[2][0]-st[3][0],9)))
def fact():v=r.normal(size=2)+1j*r.normal(size=2);v/=np.linalg.norm(v);return np.outer(v,v.conj()),v
F=[fact() for _ in range(7)];X=sum(f for f,_ in F);print('3. time^2 of 7 facts %.6f, sum of differences two by two %.6f'%(np.linalg.det(X).real,sum(1-abs(np.vdot(F[i][1],F[j][1]))**2 for i in range(7) for j in range(i))))
print('4. size of our empty space at -1,-1/2,0,1/2,1:',np.round(np.cosh(2*np.array([-1,-.5,0,.5,1])),2).tolist());print('5. speed at push 0,1,3,30:',[round(p/np.hypot(1,p),4) for p in(0,1,3,30)])
x=10.75/106.75;print('6. neutrinos: %.4f per family, three: %.3f, all: %.3f; warmth of those halves today %.2f K'%(x**(4/3),3*x**(4/3),3.044+3*x**(4/3),2.7255*(4/11)**(1/3)*x**(1/3)))
hb,c,G,me,mp,al,kB,Ms,Rs,yr=1.054571817e-34,299792458.,6.6743e-11,9.1093837e-31,1.67262192e-27,1/137.035999,1.380649e-23,1.98841e30,6.957e8,3.15576e7
a0=hb/me/c/al;Ry=me*c*c*al**2/2/1.602176634e-19;print('7. hydrogen: size %.4f nm, held with %.2f eV, strongest line %.2f nm'%(a0*1e9,Ry,1239.84198/(Ry/(1+me/mp)*.75)))
ag=G*mp**2/hb/c;print('8. gravity between two protons %.1e of full strength, %.0e weaker than electricity; protons in a star about %.1e = %.2f suns; the sun has %.1e'%(ag,al/ag,ag**-1.5,ag**-1.5*mp/Ms,Ms/mp))
print('   sun: %.0f thousand million years if a tenth of it burns to helium'%(.1*Ms*.007*c*c/3.828e26/yr/1e9),'| bends light by %.3f"'%(4*G*Ms/c/c/Rs*206264.8))
print('9. helium if 1 neutron for 7 protons: %.0f %%'%(100*2/8),'| light free at %.0f K'%(2.7255*1094.2))
q=json.load(open('sky_3.185.json'))['oldest light and galaxies']['q'];print('10. left over: 1 for %.1f thousand million bits of light; dark/ordinary %.1f; space %.1f'%(1/(273.9e-10*q[0])/1e9,q[1]/q[0],q[2]))
m=json.load(open('map.json'));print('11. 10^88 places = 2^%.0f; looks since %.0f; age %.2f; seconds in it %.1e'%(np.log2(2e88),m['looks'],m['age']/1e9,m['age']*yr));lk={x['name'][:12]:x['looks'] for x in m['events']};print('   ',{k:round(v) for k,v in lk.items()})
k=1.602176634e-19/kB;print('12. one electron volt is %.0f degrees; center of the sun (15.7 million) %.0f of them; one second after the start %.2f million; warmth tested by experiments, 10^12: %.0e s'%(k,15.7e6/k,(2.42/10.75**.5/1.)**.5,2.42/106.75**.5/1e12))
print('13. neutrinos today %.2f degrees above zero'%(2.7255*(4/11)**(1/3)));s=json.load(open('sky_3.185.json'))['oldest light and galaxies'];u=json.load(open('sky_3.044.json'))['oldest light and galaxies'];print('14. growth nearby 73.04+-1.04: ours %.2f+-%.2f off by %.1f sigma, usual %.2f+-%.2f by %.1f | age %.2f and %.2f'%(s['q'][2],s['err'][2],(73.04-s['q'][2])/np.hypot(1.04,s['err'][2]),u['q'][2],u['err'][2],(73.04-u['q'][2])/np.hypot(1.04,u['err'][2]),s['age'],u['age']))
c=json.load(open('neutrinos.json'));w=json.load(open('weaken_3.185.json'));a=json.load(open('arrow.json'));print('15. bend %.4f+-%.4f; own number of neutrinos %s and with helium %s; growth of empty space free: better by %.1f; empty room'%(*c['bend'],np.round(c['sky and galaxies'],2).tolist(),np.round(c['with helium 0.2458 +- 0.0013'],2).tolist(),w['better']),[np.round(v,1).tolist() for v in a.values()])
print('16. other way of combining: %.1f sigma'%((3.185-2.85)/.12),'| particles in a drop, times too few: %.0e'%(ag**-1.5/2/(1e21*18)))
k=4/7*106.75*x**(4/3);print('17. share of matter: %.2f x f/(16-f);'%k,{f:round(3.044+k*f/(16-f),3) for f in(1,.75,.5,.004)},'off by',{f:round((3.044+k*f/(16-f)-2.99)/.07,1) for f in(1,.75,.5,.004)},'most within 3 sigma %.2f'%(16*(q3:=(2.99+.21-3.044)/k)/(1+q3)))
import glob
for w in('he','hed'):
    P=np.array(sorted((json.load(open(f))['N'],json.load(open(f))['total']) for f in glob.glob('helium_%s_*.json'%w)));A,B_,_=np.polyfit(P[:,0]-3,P[:,1],2);m=3-B_/2/A;d=A**-.5;print('18.',w,'%.2f+-%.2f; 3.185 off by %.1f, 3.044 by %.1f'%(m,d,(3.185-m)/d,(3.044-m)/d))
