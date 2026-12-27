"""The run of glass_again.py, reading by reading, so that a restart of the machine loses nothing. Same readings, same seeds, same program.    python glass_again_saved.py folder"""
import sys,os,json
HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE);OUT=os.path.abspath(sys.argv[1]);sys.argv=['glass_again.py','none'];import glass_again as g
from multiprocessing import Pool
def one(i):
    f=f'{OUT}/{i}.json'
    if not os.path.exists(f):
        r=g.look(g.JOBS[i]);json.dump(r,open(f+'.part','w'));os.replace(f+'.part',f)
    return i
if __name__=='__main__':
    with Pool(4) as p:
        for n,i in enumerate(p.imap_unordered(one,range(len(g.JOBS)),chunksize=1),1):print(n,'of',len(g.JOBS),flush=True)
    json.dump([json.load(open(f'{OUT}/{i}.json')) for i in range(len(g.JOBS))],open(f'{HERE}/glass_again_runs.json','w'));print('done',flush=True)
