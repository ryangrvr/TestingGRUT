"""Read after the score of LOOSE_END.md. python loose_after.py scratch      about three minutes
1. The five states left at 7 sites: are they still there, on the same spaces, once the equations of 8 sites are added?
2. The law's own steps from blank on a grid 20 wide: does the largest tree go on rising to the lasting value?"""
import sys,os,json,subprocess
from collections import defaultdict
from multiprocessing import Pool
OUT=os.path.abspath(sys.argv[1]);HERE=os.path.dirname(os.path.abspath(__file__));sys.argv=['combined.py',OUT];sys.path.insert(0,HERE);import combined as c
def grid(w):o=subprocess.run([f'{OUT}/loose_grid','3','20','1','0','0',str(w),'60','500',str(77000+w)],capture_output=True,text=True,check=True).stdout.split();return w,float(o[1])
def states(N):
    st={};E=defaultdict(list)
    for l in subprocess.run([f'{OUT}/loose',str(N)],capture_output=True,text=True,check=True).stdout.splitlines():
        x=l.split()
        if x[0]=='n':st[int(x[1])]=tuple(map(int,x[2:]))
        else:E[int(x[1])].append((int(x[2]),int(x[3]),tuple(map(int,x[4:]))))
    rows=c.equations((st,E),'site','back',c.ONE);use=sorted({0}|{j for r in rows for j,_ in r},key=lambda i:(st[i][0],i));at={i:k for k,i in enumerate(use)};few=sum(st[i][0]<=5 for i in use)
    y=subprocess.run([f'{OUT}/exact',str(few)],input='\n'.join([str(len(rows))]+[f'{k} {at[j]} {v}' for k,r in enumerate(rows) for j,v in r]),capture_output=True,text=True,check=True).stdout.split();return N,int(y[3]),few
if __name__=='__main__':
    with Pool(4) as p:
        a=p.map_async(grid,[400000,100000,25000],chunksize=1);b=[states(N) for N in(7,8)];R={'states left on spaces of 5 sites, with all equations of spaces below this size':{n:f'{l} of {f}' for n,l,f in b},'largest tree by the law itself from blank, 20 wide, after so many rounds':dict(sorted(a.get()))}
    json.dump(R,open(f'{HERE}/loose_after.json','w'),indent=1);print(json.dumps(R,indent=1))
