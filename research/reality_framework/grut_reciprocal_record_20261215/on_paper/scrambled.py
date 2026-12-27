"""Can the cost of carrying a direction on be a mass? For WHAT_AN_END_WEIGHS.md, sections 7 to 9. No mass is put in: cells are turned at random against their neighbours.
python scrambled.py run      a minute; writes scrambled_runs.json
python scrambled.py score    once; writes scrambled.json"""
import sys,os,json
ARG=list(sys.argv);sys.argv=['loose_end.py','n'];sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)));import loose_end as l,numpy as np
from scipy.linalg import expm,eigvals
from scipy.sparse.linalg import splu
from multiprocessing import Pool
PL=[(a,b) for a in range(4) for b in range(a+1,4)];SG=np.array([l.GA[a]@l.GA[b]/2 for a,b in PL])
def spread(o,arm,c):# how far each wall turns what goes through, in each of six directions. By walls: the same for every wall. By distance: its square grows with the distance gone, measured in the end's own length
    g=np.maximum((o.A*(o.D*np.append(np.ones(3),o.N))).sum(1)/o.a,0);return np.sqrt(c*g) if arm=='by distance' else np.full(len(o.a),np.sqrt(c*o.typical))
def turns(o,arm,c):# at random, with the steady twist of the whole box taken out
    x=o.noise*spread(o,arm,c)[:,None];x=x-o.A@np.linalg.solve(o.A.T@o.A,o.A.T@x);return np.array([expm(np.einsum('p,pij->ij',y,SG)) for y in x])
def even(o,q,U,V):G=np.einsum('ca,aij->cij',o.A,l.GA);one=o.a[:,None,None]*np.eye(4);D=l.put(o,-(one-G)/2@U*np.exp(1j*(o.D@q))[:,None,None],-U.conj().transpose(0,2,1)@(one+G)/2*np.exp(-1j*(o.D@q))[:,None,None],o.S/2);return np.linalg.inv(V.T@splu(D).solve(V)/o.vol.sum())
def energy(o,arm,c,k,g):
    U=turns(o,arm,c);V=np.kron(o.vol[:,None],np.eye(4)).astype(complex);om=g*np.array([.7,.9,1.1,1.3]);M=np.array([even(o,np.append(k,1j*w),U,V) for w in om]);a=np.linalg.solve(np.vander(om,4,increasing=True).astype(complex),M.reshape(4,-1)).reshape(4,4,4);O,I=np.zeros((4,4)),np.eye(4);z=eigvals(np.block([[O,I,O],[O,O,I],[-a[0],-a[1],-a[2]]]),np.block([[I,O,O],[O,I,O],[O,O,a[3]]]));z=z[np.isfinite(z)];return float(z[np.argsort(abs(z-g))][:2].real.mean())
def go(m):
    n,seed=m;L=n**.25;o=l.World(np.random.default_rng(seed).random((n,4))*L,L,2.6);o.noise=np.random.default_rng(seed+77).normal(size=(len(o.A),6));o.N=1.;o.typical=4*o.vol.sum()/o.a.sum();R=dict(places=n,seed=seed)# typical: the distance per wall that makes both kinds cost the same
    def stretch(N):o.N=N;o.shape(N)
    for arm in('by walls','by distance'):
        R[arm]={}
        for c in(.02,.01):
            g=3*c;E=energy(o,arm,c,np.zeros(3),g);k=E/3;I=[]
            for d in np.eye(3):T=energy(o,arm,c,k*d,np.hypot(E,k))-E;I.append((k*k-T*T)/(2*T)/E)
            e=.01;stretch(1+e);a=energy(o,arm,c,np.zeros(3),g);stretch(1-e);b=energy(o,arm,c,np.zeros(3),g);stretch(1.);R[arm][c]=dict(rest_over_three_c=E/g,inertial_over_rest=float(np.mean(I)),clock_over_rest=(a-b)/(2*e)/E)
    return R
if __name__=='__main__' and ARG[1]=='try':r=go((int(ARG[2]),int(ARG[3])));[print(a,c,{k:round(v,4) for k,v in x.items()}) for a in('by walls','by distance') for c,x in r[a].items()]
MESHES=[(16+i//2,921+i) for i in range(8)]
def score():
    A=json.load(open(f'{l.HERE}/scrambled_runs.json'));q=lambda arm,k:[r[arm]['0.01'][k] for r in A];D={k:q('by distance',k) for k in('rest_over_three_c','inertial_over_rest','clock_over_rest')};W={k:q('by walls',k) for k in D};far=max(abs(x-1) for k in('inertial_over_rest','clock_over_rest') for x in D[k]);dead=min(abs(x-1) for x in W['clock_over_rest'])<.1
    V={'by distance':'nothing is said' if dead else 'the three masses agree' if far<.05 and all(.85<x<1.15 for x in D['rest_over_three_c']) else 'they do not agree' if far>.1 else 'not decided','by walls':'the clock reads three quarters' if all(.7<=x<=.8 for x in W['clock_over_rest']) else 'something else'}
    json.dump(dict(verdict=V,by_distance={k:[min(v),float(np.median(v)),max(v)] for k,v in D.items()},by_walls={k:[min(v),float(np.median(v)),max(v)] for k,v in W.items()}),open(f'{l.HERE}/scrambled.json','w'),indent=1);print(open(f'{l.HERE}/scrambled.json').read())
if __name__=='__main__' and ARG[1]=='run':
    with Pool(4) as p:A=p.map(go,MESHES[::-1],chunksize=1)
    json.dump(A,open(f'{l.HERE}/scrambled_runs.json','w'),indent=1);print('done',len(A))
if __name__=='__main__' and ARG[1]=='score':score()
