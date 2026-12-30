"""One stuff that drives the burst, remembers, and makes light: energy that goes down in steps.   python flux.py
Energy q^2 |n|^2 / 2 with whole numbers n (four-forms, Bousso and Polchinski). A bubble wall takes n to n-b.
Pattern and pace from Winkler and Freese (2011.12980): strength 0.06 x^(-5/3), steps per growth-step 1.4 x, x = (rate)^(1/4)/H,
color 1 + (5/12)(4 H'/H - rate'/rate). Barrier for a thin wall: B = 27 pi^2 T^4/(2 dV^3), T the same for all steps."""
import json,itertools
import numpy as np
out={}
# ---- 1. the reviewer's two histories --------------------------------------------------------------
E=lambda n:.5*np.dot(n,n);drop=lambda n,b:E(np.array(n))-E(np.array(n)-np.array(b))
for h in([(3,1),(2,1),(1,1)],[(3,1),(2,0),(1,-1)]):print('energies',[float(E(np.array(n))) for n in h],'best drop with (1,1):',max(drop(h[-1],b) for b in((1,1),(-1,-1))),' with (1,-1):',max(drop(h[-1],b) for b in((1,-1),(-1,1))))
# ---- 2. two can be relabelled, three in a ring cannot ---------------------------------------------
def classes(s,N=5):                                      # three kinds, walls that change two at once: (1,s12,0),(0,1,s23),(s31,0,1) and their opposites
    B=[(1,s[0],0),(0,1,s[1]),(s[2],0,1)];r={}
    for sg in itertools.product((1,-1),repeat=3):
        n=np.array(sg)*N;d=tuple(sorted((max(drop(n,b),drop(n,-np.array(b))) for b in B),reverse=True));r[d]=r.get(d,0)+1
    return r
for s in((1,1,1),(1,-1,-1),(-1,-1,-1),(1,1,-1)):print('ring sign %+d'%(s[0]*s[1]*s[2]),'walls',s,'-> drops for the 8 memories of equal energy:',{tuple(float(x) for x in k):v for k,v in classes(s).items()})
both=[(1,1,0),(1,-1,0),(0,1,1),(0,1,-1),(1,0,1),(-1,0,1)];print('with every mirror image present:',len({tuple(sorted(max(drop(np.array(g)*5,b),drop(np.array(g)*5,-np.array(b))) for b in both)) for g in itertools.product((1,-1),repeat=3)}),'kind of future')
# ---- 3. does it stop at zero? -----------------------------------------------------------------------
A=2.1e-9;xs=(A/.06)**-.6;c=1.4*xs;out['steps per growth-step']=c;print('steps of energy per step of growth: %.2e'%c)
for tilt in(.032,.027):
    for B in(1.,.1,1e-3,1e-9):                           # barrier when our waves were made; red color needs B < 4/3
        e=tilt*.6/(1-.75*B);n0=c/e;u=np.geomspace(1,1/n0,2000001);pace=c*np.exp(np.maximum(-.25*B*(u**-3-1),-700))/u;i=np.argmax(pace<1) if (pace<1).any() else -1
        out[f'color {1-tilt}, barrier {B}']=dict(steps=n0,stuck_at=float(u[i]),energy_left=float(u[i]**2));print('color %.3f barrier %.0e: %.1e steps to zero, '%(1-tilt,B,n0),'stuck with %.1e of the energy left'%u[i]**2 if i>0 else 'reaches zero')
    print('   to reach zero the barrier may be at most %.0e'%(4*np.log(c*n0)/n0**3))
# ---- 4. with a negative rest of energy it reaches zero, and goes on -----------------------------------
for tilt in(.032,.027):
    N=5/9/tilt;V=1e16*np.exp(N-55.8);print('straight chain, color %.3f: %.0f growth-steps left, so the energy scale is about %.1g GeV (known: Winkler, Freese and others)'%(1-tilt,N,V))
    Nq=5/6/tilt;print('   for the bare square law without barrier: %.0f growth-steps, %.1g GeV'%(Nq,1e16*np.exp(Nq-55.8)))
print('when the energy passes zero the next step comes after 1/%.0f of the age of the world or sooner'%(c/2))
json.dump(out,open('flux.json','w'),indent=1)
