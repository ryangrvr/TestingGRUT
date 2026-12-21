from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import sys, json, subprocess
here=Path(__file__).resolve().parent
prev=here.parent/'phase_organized_cooling'
sys.path.insert(0,str(prev))
def chart(p,i):return p if i==169 else (p/'second' if i==162 else p/f'other{i}')
def settings(p,i):return json.loads((chart(p,i)/'chart.json').read_text())
def build(w,k):
    w.mkdir(exist_ok=True,parents=True)
    subprocess.run(['g++','-O3','-std=c++17','-fno-math-errno','-ffp-contract=off',here/(k+'.cpp'),'-o',w/k],check=True)
def call(v):subprocess.run(list(map(str,v)),check=True)
def save(p,obj):
    p.write_text(json.dumps(obj,default=lambda a:a.tolist(),allow_nan=False,indent=1)+'\n')
def pool(work,jobs,n=5):
    with ThreadPoolExecutor(n) as a:list(a.map(work,jobs))
def args():return tuple(Path(x).resolve() for x in sys.argv[1:3])
def load(w,name):return np.loadtxt(w/(name+'.txt'),ndmin=2)
def prefix(i,e,s,mode='odd'):return f'{mode}{i}_{e}_{s}'
