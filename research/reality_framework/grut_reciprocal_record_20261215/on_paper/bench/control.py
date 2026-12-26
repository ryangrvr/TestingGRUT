"""Step 1 of the route: can the bench say yes to a law that is known to work? One dimension less, cells of four sites, space a closed surface.
python control.py [scratch]
The known law is the smallest Turaev-Viro state sum that is not trivial. Each link carries 0 or 1, and a triangle may not have exactly one 1. Its numbers all follow from the golden ratio.
Exact arithmetic modulo 2^61 - 1. Spaces of up to 7 sites, then of up to 8. Half a minute on four cores"""
import sys,os,subprocess,tempfile
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor as Pool
HERE=os.path.dirname(os.path.abspath(__file__));OUT=sys.argv[1] if len(sys.argv)>1 else tempfile.mkdtemp();P=2**61-1
for o in('surfaces','exact'):subprocess.run(['g++','-O3','-march=native','-std=c++17','-w','-o',f'{OUT}/{o}',f'{HERE}/{o}.cpp'],check=True)
inv=lambda a:pow(a,-1,P)
def root(a):r=pow(a%P,(P+1)//4,P);return r if r*r%P==a%P else None
five=root(5);d=next(x for x in((1+five)*inv(2)%P,(1-five)*inv(2)%P) if root(x));assert d*d%P==(d+1)%P# the golden ratio, or its other root, which obeys the same rules
KNOWN=dict(d=d,site=inv(1+d*d),cell=[1,inv(root(d)),inv(d),inv(d),-inv(d*d)%P])# weight of a link with 1, of a site inside, and of a cell with 0, 3, 4, 5 and 6 ones
def spoil(**k):x={**KNOWN,'cell':list(KNOWN['cell'])};[x['cell'].__setitem__(int(n[1:]),v) if n[0]=='c' and n[1:].isdigit() else x.__setitem__(n,v) for n,v in k.items()];return x
G={1:1,2:271828182845904523%P,3:314159265358979323%P}# how much each kind of writing counts when several are added up at one place. No pattern in them, so nothing can cancel by luck
def spaces(N,carry,x):
    q=subprocess.run([f'{OUT}/surfaces',str(N),str(int(carry)),str(x['d']),str(x['site'])]+[str(v) for v in x['cell']],capture_output=True,text=True,check=True).stdout;n={};ones={};W=defaultdict(dict);R=defaultdict(list)
    for l in q.splitlines():
        y=l.split()
        if y[0]=='n':n[int(y[1])]=int(y[2]);ones[int(y[1])]=int(y[3])
        elif y[0]=='s':W[int(y[1])][int(y[2])]=tuple(map(int,y[3:]))
        else:k=int(y[2]);R[int(y[1])].append((k,tuple(map(int,y[3:3+k])),[(int(a),int(b)) for a,b in zip(y[4+k::2],y[5+k::2])]))
    return n,ones,W,R
def equations(N,carry,x,place,cost,start=0):
    n,ones,W,R=spaces(N,carry,x);rows=set()
    for i in R:
        if n[i]==4:continue# the first cell is where a world begins
        def row(L):# several writings, each with its weight, against the state at hand
            r=defaultdict(int)
            for g,back in L:
                if cost=='gives the state back':r[i]+=g
                for j,v in back:r[j]-=g*v
            if cost=='one for each wall':r[i]+=1
            return tuple(sorted((j,v%P) for j,v in r.items() if v%P))
        if place=='writing':q=[row([(1,b)]) for k,_,b in R[i]]
        if place=='wall':q=[row([(G[k]*inv(k),b) for k,read,b in R[i] if w in read]) for w in W[i]]
        if place=='site':q=[row([(G[k]*sum(v in W[i][w] for w in read)*inv(3*k),b) for k,read,b in R[i] if any(v in W[i][w] for w in read)]) for v in range(n[i])]
        if place=='space':q=[row([(G[k],b) for k,_,b in R[i]])]
        rows|={r for r in q if r}
    if start:rows|={((0,(-x['cell'][max(0,ones[i]-2)]*start)%P),(i,1)) for i in n if n[i]==4 and i}# the state at the first cell is the weight of one cell
    return n,rows
def begins(job):
    law,N=job;n,rows=equations(N,*law);few=sum(v<=N-2 for v in n.values());at={i:k for k,i in enumerate(sorted(n,key=lambda i:(n[i],i)))};assert at[0]==0;out=[str(len(rows))]+[f'{k} {at[j]} {v}' for k,r in enumerate(rows) for j,v in r];y=subprocess.run([f'{OUT}/exact',str(few)],input='\n'.join(out),capture_output=True,text=True,check=True).stdout.split();return int(y[0]),int(y[1]),len(rows),len(n),int(y[3]),few
B,O='gives the state back','one for each wall';one=dict(d=1,site=1,cell=[1]*5)
LAWS={'known law, at every writing by itself':(1,KNOWN,'writing',B),'the same, from the weight of one cell':(1,KNOWN,'writing',B,1),'the same, from twice that weight':(1,KNOWN,'writing',B,2),'known law, at every wall':(1,KNOWN,'wall',B),'known law, at every site':(1,KNOWN,'site',B),
    'spoiled: cell with six ones':(1,spoil(c4=(KNOWN['cell'][4]+1)%P),'wall',B),'spoiled: cell with four ones':(1,spoil(c2=(KNOWN['cell'][2]+1)%P),'wall',B),'spoiled: weight of a link':(1,spoil(d=(d+1)%P),'wall',B),'spoiled: weight of a site':(1,spoil(site=(KNOWN['site']+1)%P),'wall',B),'spoiled: cell with six ones, at every site':(1,spoil(c4=(KNOWN['cell'][4]+1)%P),'site',B),
    'links carry nothing, a wall costs one':(0,one,'wall',O),'links carry nothing, a wall costs one, at every site':(0,one,'site',O),'today: one equation for the whole of space':(0,one,'space',O)}
if __name__=='__main__':
    J=[(LAWS[n],N) for n in LAWS for N in(7,8)]
    with Pool(4) as p:R=dict(zip([(n,N) for n in LAWS for N in(7,8)],p.map(begins,J)))
    for n in LAWS:print(f'{n:54s}','   '.join(f'{N} sites: {("no ","yes")[R[n,N][0]]} ({R[n,N][2]} equations, {R[n,N][3]} unknowns; left on spaces of up to {N-2} sites: {R[n,N][4]} of {R[n,N][5]})' for N in(7,8)))
