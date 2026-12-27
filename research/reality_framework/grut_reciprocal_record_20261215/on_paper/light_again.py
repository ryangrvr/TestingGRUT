"""The second frozen test of LIGHT.md, section 7: the same as light.py, at cost 0.85, on fresh spaces.
python light_again.py scratch run      about 25 minutes on four cores
python light_again.py scratch score    once; writes light_again.json"""
import sys,os,shutil
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)));import light as l
from multiprocessing import Pool
import pickle,subprocess
HERE=l.HERE;fresh=l.sphere;l.sphere=lambda m,seed:fresh(m,seed+100);l.COST=.85
l.PLAN=[('space',448,12,6,3000000),('grid',4,8,6,1500000),('space',963,14,9,3000000),('grid',6,10,10,1500000),('space',2010,18,14,3000000)]
if __name__=='__main__':
    os.makedirs(l.OUT,exist_ok=True)
    if l.MODE=='run':
        for o in('light','rates'):subprocess.run(['g++','-O3','-march=native','-std=c++17','-w','-o',f'{l.OUT}/{o}',f'{HERE}/{o}.cpp'],check=True)
        R=[]
        with Pool(4) as p:
            for r in p.imap(l.go,[(j,k) for j in l.PLAN for k in range(4)],chunksize=1):R.append(r);pickle.dump(R,open(f'{l.OUT}/runs.pkl','wb'));print(r['what'],r['size'],round(r['seconds']),'s',flush=True)
        print('done',flush=True)
    if l.MODE=='score':l.HERE=l.OUT;l.score();shutil.copy(f'{l.OUT}/light.json',f'{HERE}/light_again.json')
