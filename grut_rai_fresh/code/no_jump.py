"""Places move a little, and the cut by empty spheres changes over. Does the outside notice a jump? For WHICH_CUT.md, section 5. Six places lie on one empty sphere, others are around it at random. One of the six is moved by a millionth outwards or inwards. The cut is then a different one.
python no_jump.py run      the frozen test, under a minute; writes no_jump_runs.json
python no_jump.py score    once; writes no_jump.json"""
import sys,os,json,itertools as it,numpy as np,seven_places as s
from scipy.spatial import Delaunay
HERE=os.path.dirname(os.path.abspath(__file__));ARG=list(sys.argv)
cells=lambda X:sorted(tuple(sorted(int(i) for i in c)) for c in Delaunay(X).simplices)
def world(seed,others=6):
    rng=np.random.default_rng(seed)
    while 1:
        X=rng.normal(size=(6,4));X/=np.linalg.norm(X,axis=1)[:,None];Y=rng.normal(size=(others,4));Y*=(1.05+rng.exponential(.6,size=others)/np.linalg.norm(Y,axis=1)*1.)[:,None]*1.;Y=np.array([y if np.linalg.norm(y)>1.05 else y*1.1/np.linalg.norm(y) for y in Y]);P=np.vstack([X,Y]);A,B=[cells(np.vstack([X[:1]*(1+e),P[1:]])) for e in(1e-6,-1e-6)]
        if set(A)!=set(B):break
    a=sorted(set(A)-set(B));b=sorted(set(B)-set(A));return P,A,B,(len(a),len(b)),set(a+b)==set(s.SIX)
def film(seed):
    P,A,B,move,clean=world(seed);out=dict(seed=seed,move='%d-%d'%tuple(sorted(move)),clean=clean,cells=[len(A),len(B)])
    for nm,eta in(('like space',np.ones(4)),('real time',np.array([1,1,1,-1.]))):
        for by in('shape','size'):
            E,R1,i=s.outside(np.vstack([P[:1]*(1+1e-6),P[1:]]),A,eta,by);F,R2,j=s.outside(np.vstack([P[:1]*(1-1e-6),P[1:]]),B,eta,by);out[f'{nm}, {by}']=float(np.abs(R1-R2).max()/np.abs(R1).max()) if E==F else None
    return out
if __name__=='__main__' and ARG[1]=='run':
    from multiprocessing import Pool
    with Pool(4) as p:A=p.map(film,range(701,761),chunksize=2)
    json.dump(A,open(f'{HERE}/no_jump_runs.json','w'),indent=1);print('done',len(A))
if __name__=='__main__' and ARG[1]=='score':
    A=[a for a in json.load(open(f'{HERE}/no_jump_runs.json')) if a['clean'] and a['like space, shape'] is not None];O={};k=['like space, shape','like space, size','real time, shape','real time, size']
    for m in('2-4','3-3'):g=[a for a in A if a['move']==m];O[m]=dict(worlds=len(g),**{x:dict(middle=float(np.median([a[x] for a in g])),most=float(max(a[x] for a in g)),least=float(min(a[x] for a in g))) for x in k})
    ok=all(O[m]['worlds']>=10 for m in O);s1=[a[k[0]] for a in A];s2=[a[k[1]] for a in A];V='nothing is said' if not ok or np.median(s2)<1e-2 else 'yes' if np.mean(np.array(s1)<=1e-3)>=.95 and max(s1)<=1e-2 else 'no' if np.median(s1)>1e-2 else 'not decided'
    json.dump(dict(no_jump_if_shapes_agree=V,moves=O),open(f'{HERE}/no_jump.json','w'),indent=1);print('no jump if shapes agree:',V,json.dumps(O,indent=1))
if __name__=='__main__' and ARG[1]=='pilot':
    for q in range(1,13):r=film(q);print({k:(float('%.1e'%v) if isinstance(v,float) else v) for k,v in r.items()})
