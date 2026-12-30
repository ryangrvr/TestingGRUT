"""Whole steps in real time: what a closed horizon can do, and what happens after a large boost. For WHOLE_STEPS.md. Exact, seconds.    python whole_steps.py"""
import itertools as it,math,numpy as np
def ways(J):# in how many ways do these halves add up to nothing?
    c={0:1}
    for j in J:
        d={}
        for a,n in c.items():
            for b in range(abs(a-j),a+j+1,2):d[b]=d.get(b,0)+n
        c=d
    return c.get(0,0)
if __name__=='__main__':
    print('four walls of a half: ways',ways((1,1,1,1)),'| one of them a half larger:',ways((2,1,1,1)),'| two of them:',ways((2,2,1,1)),'| one larger, and a loose end inside:',ways((2,1,1,1,1)))
    bad=sum(1 for n in range(2,8) for J in it.product(range(1,5),repeat=n) if sum(J)%2 and ways(J));print('closed surfaces with up to 7 walls, odd in all and still possible:',bad)
    G,c,Ms,h=6.6743e-11,2.99792458e8,1.98847e30,1.054571817e-34;t=G*Ms/c**3
    print('a hole of one sun without spin: step of one half %.2f Hz, step of two %.2f Hz | of 30 suns %.1f and %.1f'%(1/16/math.pi/t,1/8/math.pi/t,1/16/math.pi/t/30,1/8/math.pi/t/30))
    # version A: the turn about a contact is what the size is the step of. Then a turn by 4 pi, or by 2 pi for a closed surface, is no turn at all
    for nm,e in(('2 pi',2*math.pi),('4 pi',4*math.pi)):g=math.cosh(e);print('a boost by',nm,': gamma %.1f, speed of light less one part in %.0f'%(g,1/(1-math.tanh(e))),'| electron of %.4g GeV, proton of %.4g GeV'%(g*.51099895e-3,g*.93827209))
    print('reached: electrons at LEP, 104.5 GeV: gamma %.0f. Protons at the LHC, 6800 GeV: gamma %.0f'%(104.5/.51099895e-3,6800/.93827209))
    print('what a smooth horizon still knows after 2 pi: sech^2(pi) = %.6f. With whole steps: 1'%(1/math.cosh(math.pi)**2))
    # version B: sizes come in whole steps, but a contact turns as real boosts do. The boost of one contact, in the smallest set of states that holds the size k and all larger turns
    def boost(k,m,g,top):# k, m in halves. The well-known matrix of a boost along the contact
        k,m=k/2,m/2;p=g*(k+1);J=np.arange(k,top+.1);a=np.array([m*p*k/(j*(j+1)) for j in J]);b=np.array([math.sqrt((j*j-k*k)*(j*j+p*p)/(4*j*j-1))/j*math.sqrt(j*j-m*m) for j in J[1:]]);return np.diag(a)+np.diag(b,1)+np.diag(b,-1)
    for top in(50,200,800):
        K=boost(1,1,1.,top);w,v=np.linalg.eigh(K);i=np.argsort(abs(w))[:2];q=abs(v[0])**2;print('real boosts, largest turn kept',top,': size of the contact by the mean of its boost %.4f'%(q@w),'| spread %.4f'%math.sqrt(q@w**2-(q@w)**2),'| gap between neighbouring values near nought %.4f'%np.diff(np.sort(w[abs(w)<1])).max(),end='')
        print(' | left after a boost by 2 pi: %.2e'%abs(q@np.exp(-2j*math.pi*w)))
