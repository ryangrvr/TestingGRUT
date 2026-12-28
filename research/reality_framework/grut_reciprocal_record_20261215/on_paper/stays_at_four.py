"""Does a world that listens in threes stay at four equal tones as it grows? For ONE_TWO_THREE.md, section 8. The worlds of one_two_three.py, unchanged.
python stays_at_four.py run      the frozen test, about a quarter of an hour on four cores; writes stays_at_four_runs.json
python stays_at_four.py score    once; writes stays_at_four.json"""
import sys,json,time;ARG=list(sys.argv);sys.argv=['x','n'];import torus_or_turns as t;w=t.w;c=t.c;np=t.np;o=w.o;HERE=w.HERE
JOBS=[(3,2,120,s,110000) for s in range(9821,9827)]+[(2,2,120,s,110000) for s in range(9831,9835)]+[(3,2,80,s,110000) for s in range(9841,9849)]
def middle(n):# half way between networks and real solids of that size, in the reviewer's exam
    v=[]
    for s in range(8):q=np.random.default_rng(700+s);A=c.real('turns',n,4,q);v.append((c.product(A,4),c.product(o.mixed(A,q),4)))
    return float(np.mean(v)),np.mean(v,0).round(3).tolist()
def turns(a,m):A=w.net(a);return bool(a['alike']==4 and a['spread']<=1.3 and a['jump']>=1.4 and t.nine(A)[0]>=.5 and c.product(A,4)>=m)
if __name__=='__main__' and ARG[1]=='run':
    with o.Pool(4) as p:A=p.map(w.cool,JOBS,chunksize=1)
    json.dump(A,open(f'{HERE}/stays_at_four_runs.json','w'));print('done',len(A))
if __name__=='__main__' and ARG[1]=='score':
    A=json.load(open(f'{HERE}/stays_at_four_runs.json'));M={n:middle(n) for n in(80,120)};G=lambda l,n:[a for a in A if a['laws']==l and a['places']==n];N={k:sum(turns(a,M[k[1]][0]) for a in G(*k)) for k in((3,120),(2,120),(3,80))}
    five=sum(a['alike']>4 for a in G(3,80));shut='yes' if N[3,80]>=6 and five<=1 else 'no' if five>=4 or N[3,80]<=2 else 'not decided';stay='nothing is said' if N[2,120]>=3 else 'yes' if N[3,120]>=5 else 'no' if N[3,120]<=2 else 'not decided'
    json.dump(dict(at_80_three_shuts_out_five=shut,at_120_it_stays_at_four=stay,worlds_of_turns={f'{k[0]} laws, {k[1]} places':[v,len(G(*k))] for k,v in N.items()},exam_real_and_network={str(n):M[n][1] for n in M},alike={f'{k[0]} laws, {k[1]} places':[a['alike'] for a in G(*k)] for k in N}),open(f'{HERE}/stays_at_four.json','w'),indent=1);print('80: five shut out',shut,'| 120: stays at four',stay,'|',N,M)
    for a in A:B=w.net(a);print(a['laws'],a['places'],a['seed'],'alike',a['alike'],'%.2f %.2f'%(a['spread'],min(99,a['jump'])),'weakest %.2f exam %.2f'%(t.nine(B)[0],c.product(B,4)),'turns',turns(a,M[a['places']][0]),'cost',np.round(a['cost'],3),'steps %.2f'%a['steps'],a['tones'])
