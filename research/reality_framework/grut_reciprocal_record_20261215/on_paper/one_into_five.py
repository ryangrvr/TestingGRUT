"""One cell is divided into five by putting a place into it. The outside stays as it is, and the number of cells is fixed. Does the rule hold the volume, or is it free? The configurations are the reviewer's, the weights are the rule's. For VOLUME_AND_COUNT.md.
python one_into_five.py run     the frozen test; writes one_into_five_runs.json
python one_into_five.py score   once; writes one_into_five.json"""
import sys,os,json,math
argv7=list(sys.argv);HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE);sys.argv=['x','n']
import numpy as np
from closed_world import World,even,FIT
OUT=40;IN=(14,18,20,22,26,30,34,38,42,46)
def volume(o,n):x=(1+3*n*(n+2)/(o*(o+2)))/4;return 5*math.sqrt((x-.375)/.625) if x>.375 else None# all five together, against the one
def job(n,o=OUT):
    W=World(even(o,n),5);z=W.whole(FIT);w=[float(np.linalg.norm(c[3])) for c in W.cells];N=sum(W.cells[1][1].j.values())/20+.5;return dict(inner=n,outer=o,volume=volume(o,n),joining=float(abs(z)/np.prod(w)),cell=w[1]*N**2.25*2**.5)
if __name__=='__main__' and argv7[1:]==['run']:
    from multiprocessing import Pool
    with Pool(4) as p:A=p.map(job,IN[::-1],chunksize=1)
    json.dump(A,open(f'{HERE}/one_into_five_runs.json','w'),indent=1);print('done')
if __name__=='__main__' and argv7[1:]==['score']:
    A=sorted(json.load(open(f'{HERE}/one_into_five_runs.json')),key=lambda a:a['inner']);B=[a for a in A if a['volume']];J=[a['joining'] for a in B];big=max(a['cell'] for a in B if a['volume']>=4);small=max(a['cell'] for a in B if a['volume']<=3);none=[a['cell'] for a in A if not a['volume']]
    V='free' if min(J)>=.3 and max(J)<=.8 and big>=.5*small else 'held' if min(J)<=.01 or big<=.01*small else 'not decided'
    json.dump(dict(the_volume_is=V,volumes=[min(a['volume'] for a in B),max(a['volume'] for a in B)],joining=[min(J),max(J)],strongest_cell_at_large_volume=big,strongest_cell_at_small_volume=small,cell_without_a_body=none,cases=A),open(f'{HERE}/one_into_five.json','w'),indent=1);D=json.load(open(f'{HERE}/one_into_five.json'));print({k:v for k,v in D.items() if k!='cases'});[print({k:(round(v,4) if isinstance(v,float) else v) for k,v in a.items()}) for a in A]
