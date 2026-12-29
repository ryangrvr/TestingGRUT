"""Three kinds of matter as one end seen along the three directions of space. What comes out with no number put in, and with one? For THE_CHAIN.md, link 5. Exact, seconds.    python three_directions.py"""
import numpy as np,math
s=[np.array([1,1])/2**.5+0j,np.array([1,1j])/2**.5,np.array([1,0])+0j]# an end that points along x, y, z
G=np.array([[np.vdot(a,b) for b in s] for a in s]);own=(abs(np.diag(G))**2).sum();shared=(abs(G)**2).sum()-own;l=np.sort(np.linalg.eigvalsh(G));turn=np.angle(G[0,1]*G[1,2]*G[2,0])
print('how much an end that points one way points another: every pair',np.round(abs(G[0,1]),6),'| own part %.12f of the whole'%(own/(own+shared)),'| turn of going round all three: %.10f, pi/4 = %.10f, for each %.6f'%(turn,math.pi/4,turn/3));m=l**2/l.max()**2
print('masses if a mass is this table twice, against the heaviest:',np.round(m,6),'middle one exactly',7-4*3**.5)
me,mm,mt,et=.51099895,105.6583755,1776.93,.09
print('seen: electron %.6f, muon %.6f'%(me/mt,mm/mt));r=np.sqrt([me,mm,mt]);print('own part seen %.6f'%(r.sum()**2/3/(r**2).sum()));a=r.mean();c=(r/a-1)/2**.5;d=math.acos(c[2]);print('turn for each seen: %.6f'%d,'against pi/12 = %.6f and 2/9 = %.6f'%(math.pi/12,2/9))
def tau(e,m):# own = shared, two masses put in
    a,b=e**.5,m**.5;return (2*(a+b)+math.sqrt(3*(a*a+4*a*b+b*b)))**2
print('with own = shared, electron and muon put in: tau = %.3f MeV, seen %.2f +- %.2f, off by %.1f of its error'%(tau(me,mm),mt,et,(tau(me,mm)-mt)/et))
f=lambda d:np.sort([(1+2**.5*math.cos(d+2*math.pi*k/3))**2 for k in range(3)]);q=f(math.pi/12);print('own = shared and the turn pi/12 : middle over heaviest %.5f, lightest over heaviest %.1e'%(q[1]/q[2],q[0]/q[2]))
D21,D31=7.5e-5,2.52e-3
def nu(sign,order):# three neutrinos that follow the same sentence, one root may be negative
    from scipy.optimize import brentq;out=[]
    def three(x):return (x,math.sqrt(x*x+D21),math.sqrt(x*x+D31)) if order=='normal' else (math.sqrt(x*x+D31-D21),math.sqrt(x*x+D31),x)
    g=lambda x:(lambda m:(sum(z*math.sqrt(v) for z,v in zip(sign,m)))**2/3/sum(m)-.5)(three(x));X=np.geomspace(1e-7,.5,4000);Y=[g(x) for x in X]
    for a,b,u,v in zip(X[:-1],X[1:],Y[:-1],Y[1:]):
        if u*v<0:z=brentq(g,a,b);out.append((np.round(np.array(three(z))*1000,2).tolist(),round(sum(three(z))*1000,1)))
    return out
import itertools as it
for o in('normal','inverted'):
    for sg in((1,1,1),(-1,1,1),(1,-1,1),(1,1,-1)):
        for z in nu(sg,o):print('neutrinos,',o,sg,'thousandths of an eV',*z)
