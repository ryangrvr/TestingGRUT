"""Written after the second scored run, to explore why gates 5 to 7 failed. Not a gate.
python longer.py scored_scratch run | read     8,000 cells from both starts, left to run four times longer"""
import sys,os,json,subprocess
import numpy as np
from concurrent.futures import ThreadPoolExecutor as Pool
MODE=sys.argv[2];sys.argv[2]='none'
import twice
OUT=twice.OUT
J=[(f'more3_{a}_8000_{t}',dict(target=8000,ka=a,kc=c,clock=1,warm=20000,sweeps=100000,every=1000,src=2,steps=300,seed=s,**({'long':4000,'longka':3} if t=='long' else {}))) for (a,c,t),s in zip([(a,c,t) for a,c in twice.A3 for t in('fat','long')],range(27124001,27124005))]
def go(j):
    with open(f'{OUT}/{j[0]}.jsonl','w') as o:return subprocess.run([f'{OUT}/write3']+[f'{a}={b}' for a,b in j[1].items()],stdout=o).returncode
if MODE=='run':
    with Pool(4) as p:print(list(p.map(go,J)))
else:
    R={}
    for n,_ in J:r=[json.loads(l) for l in open(f'{OUT}/{n}.jsonl')];R[n]=dict(cells=round(float(np.mean([x['N'] for x in r[60:]]))),duration_every_20000_sweeps=[round(float(np.mean([x['time'][1] for x in r[i:i+20]])),1) for i in range(0,120,20)],space_every_20000_sweeps=[round(float(np.mean([x['time'][2] for x in r[i:i+20]]))) for i in range(0,120,20)])
    json.dump(R,open(f'{twice.HERE}/longer.json','w'),indent=1);[print(k,v) for k,v in R.items()]
