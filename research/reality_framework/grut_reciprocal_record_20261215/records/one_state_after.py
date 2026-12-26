"""Read after the score of ONE_STATE.md: the largest grid once more, each beginning by itself and with more time for the one tree. Two to four minutes.
python one_state_after.py scratch"""
import sys,os,subprocess,json
from multiprocessing import Pool
OUT=os.path.abspath(sys.argv[1]);HERE=os.path.dirname(os.path.abspath(__file__))
def grid(a):return list(map(float,subprocess.run([f'{OUT}/held_grid',*map(str,a)],capture_output=True,text=True,check=True).stdout.split()))
G=[(48,q,s,w,40,50,9000+s) for q in(1/16,1/4) for s,w in((1,24000),(0,8000))]
if __name__=='__main__':
    with Pool(4) as p:R={f'start counts 1/{round(1/a[1])}, 48 wide, from {"one tree" if a[2] else "blank"}, {a[3]} rounds first':dict(hold=o[0],largest_tree=o[1],trees_per_place=o[2],reach_in_steps=sum(o[4:])/o[4],same_tree_at_1_2_4_8_16_24=[o[3+r] for r in(1,2,4,8,16,24)]) for a,o in zip(G,p.map(grid,G,chunksize=1))}
    json.dump(R,open(f'{HERE}/one_state_after.json','w'),indent=1)
    for k,v in R.items():print(k,v)
