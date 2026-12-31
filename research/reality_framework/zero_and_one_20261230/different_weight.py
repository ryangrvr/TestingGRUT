"""1. Is weight a tie there and back?  2. Is 'as much different as same' the lowest place of a hill of products of four?   python different_weight.py"""
import numpy as np, sympy as sp
rng=np.random.default_rng(1)
# 1. ties turn one half (L) into the other (R). A word of n ties L<-R (Y) and R<-L (Y+): where does it lead? ------------------------------
def words(n):                                                       # all products of n ties that fit together; Y: R->L, Yd: L->R
    out=[('Y',),('D',)]
    for _ in range(n-1):out=[w+(x,) for w in out for x in 'YD' if x!=w[-1]]
    return out
for n in range(1,7):
    k=[('from one half to the other' if (w[0]=='Y')==(w[-1]=='Y') else 'back to the same half') for w in words(n)];print('   %d ties in a row: %s'%(n,', '.join(sorted(set(k)))))
A=rng.normal(size=(3,3))+1j*rng.normal(size=(3,3));Z=np.zeros((3,3));H=np.block([[Z,A],[A.conj().T,Z]]);e=np.sort(np.abs(np.linalg.eigvalsh(H)))[::2];s=np.sort(np.linalg.svd(A)[1]);sq=np.sort(np.sqrt(np.linalg.eigvalsh(A@A.conj().T)))
print('1. energy at rest from the law of motion, for a tie between three and three: equal to ONE tie: %.0e, its square equal to there-and-back: %.0e'%(np.abs(e-s).max(),np.abs(e**2-sq**2).max()))
U,V=[np.linalg.qr(rng.normal(size=(3,3))+1j*rng.normal(size=(3,3)))[0] for _ in 'ab'];B=U@A@V.conj().T;print('   tie x tie (without turning back) depends on how one names the two halves: weights of Y Y %s, renamed %s ; of Y Y+ %s, renamed %s'%tuple(np.round(np.sort(np.linalg.svd(q)[1]),2) for q in(A@A,B@B,A@A.conj().T,B@B.conj().T)))
# the only other place for a square: both ends of a tie bring how much of them is there (z_left z_right). One tie for all families, then weight = z^2 if both halves are there alike
m=dict(e=(.51099895,105.6583755,1776.93),u=(2.16,1273.,172520.),d=(4.70,93.5,4183.));print('   both ends alike would give up and down quarks the same ratios (their left halves are the same thing): lightest/heaviest %.1e and %.1e, middle/heaviest %.1e and %.1e'%(m['u'][0]/m['u'][2],m['d'][0]/m['d'][2],m['u'][1]/m['u'][2],m['d'][1]/m['d'][2]))
print('   and neutrinos those of electron, muon, tau: middle/heaviest %.3f ; measured at least %.3f'%(m['e'][1]/m['e'][2],np.sqrt(7.5e-5/2.5e-3)))
own=lambda t:abs(sum(t))**2/len(t)/sum(abs(x)**2 for x in t)
print('   share of "the same" in sqrt(m): e mu tau %.6f, up %.3f, down %.3f ; in m itself: %.3f %.3f %.3f'%tuple(own(np.sqrt(m[k])) for k in 'eud'),*[] ) if 0 else print('   share of "the same" in the root of weight: e mu tau %.6f, up %.3f, down %.3f | in weight itself: %.3f, %.3f, %.3f'%(*[own(np.sqrt(np.array(m[k]))) for k in 'eud'],*[own(np.array(m[k])) for k in 'eud']))
t=np.array([1,1j]);print('2. "three is the smallest number": with ties that carry a phase, two families are enough. Ties 1 and i: share of "the same" %.3f, both with weight'%own(t))
# 2. hill of products of four for nine ties A (a table that is its own mirror): all products of four that do not change when the families are renamed --------
s_,t_,a,b,c,d=sp.symbols('s t a b c d',positive=True);V=a*s_**4+b*s_**2*t_**2+c*t_**4;x=sp.symbols('x',positive=True);v=(a*x**2+b*x*(1-x)+c*(1-x)**2);x0=sp.solve(sp.diff(v,x),x)[0];print('3. hill a s^4 + b s^2 t^2 + c t^4 (s = "same", t = "different"): lowest at share of "the same" =',sp.simplify(x0),'; that is 1/2 only for',sp.solve(sp.Eq(x0,sp.Rational(1,2)),a),'= a ; change with a at that place:',sp.simplify(sp.diff(x0,a).subs(c,a)))
def low(p,n=6):                                                     # all six products: (trA)^4, (trA)^2 trA2, (trA2)^2, trA trA3, trA4 ; lowest direction on the unit ball, A diagonal
    best=(9,None)
    for _ in range(n):
        y=rng.normal(size=3);y/=np.linalg.norm(y);st=.1
        f=lambda y:p[0]*y.sum()**4+p[1]*y.sum()**2*(y@y)+p[3]*y.sum()*(y**3).sum()+p[4]*(y**4).sum()
        fy=f(y)
        for _ in range(260):
            z=y+st*rng.normal(size=3);z/=np.linalg.norm(z);fz=f(z)
            if fz<fy:y,fy=z,fz;st*=1.3
            else:st*=.93
        if fy<best[0]:best=(fy,y)
    return own(best[1])
q=np.array([low(rng.normal(size=5)) for _ in range(1500)]);print('4. 1500 hills with numbers drawn at random: lowest place at "all the same" (1): %.2f, at "only different" (0): %.2f, two alike one apart or in between: %.2f ; within 1 in 100 of 1/2: %.3f, within 1 in 1000: %.4f'%(np.mean(q>.999),np.mean(q<.001),np.mean((q>.001)&(q<.999)),np.mean(abs(q-.5)<.01),np.mean(abs(q-.5)<.001)))
h=[(np.mean((q>u)&(q<u+.1))) for u in np.arange(0,1,.1)];print('   how often in each tenth:',' '.join('%.2f'%z for z in h))
