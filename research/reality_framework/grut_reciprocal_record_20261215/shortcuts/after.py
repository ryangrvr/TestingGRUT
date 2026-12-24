"""Written after the scored run. It changes no gate and gives no verdict.
python after.py scored_scratch [scratch of the four-dimensions charter] [scratch of the price-range charter]
Two independent checks of the verdict, and further readings of the same runs. The other two folders are only for the last reading, how long worlds take to settle"""
import sys,os,json,itertools
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import shortest_path
D=sys.argv[1];EARLIER=sys.argv[2:];sys.argv=['x',D,'none']
import shortcuts as f
J=json.load(open(f'{f.HERE}/shortcuts.json'))['readings'];R={};top=16000;pool=f.Pool(4)
lines={(a,n):[f.ours(f'{a}_{n}_{t}')[0] for t in(1,2)] for a in f.PRICES for n in f.SIZES}
rand={(a,n,s):open(f'{f.OUT}/typical_{a}_{n}_{s}.txt').readlines() for a in f.PRICES for n in f.SIZES for s in('ours','ordinary')}
# ---- 1. the distance read again by other code: walls matched in a dictionary, ways found by SciPy
def again(l):
    c=np.array(l.split()[1:],int).reshape(-1,4);w={}
    for i,x in enumerate(c):
        for t in itertools.combinations(sorted(x),3):w.setdefault(t,[]).append(i)
    p=np.array(list(w.values()));assert p.shape==(2*len(c),2);A=csr_matrix((np.ones(len(p)),p.T),(len(c),)*2);return float(shortest_path(A,directed=False,unweighted=True).mean())
def pair(a):
    o=sum((x[::15] for x in lines[a,top]),[]);t=rand[a,top,'ours'][::15]+rand[a,top,'ordinary'][::15];return dict(spaces_read=[len(o),len(t)],largest_difference_from_the_first_tool=float(max(abs(np.array([again(l) for l in q])-f.measure(q)[:,2]).max() for q in(o,t))))
R['distance read again by other code']={str(a):pair(a) for a in f.PRICES}
# ---- 2. typical spaces again, from two more starts. The two scored starts were both farther across than typical, so a poor shuffle would have left both too long
def ring(m):# the hull of the moment curve, by Gale's rule: every site is linked to every other, and yet it is long, for its cells lie along a ring
    return f.line([sorted((i,(i+1)%m,j,(j+1)%m)) for i in range(m) for j in range(i+2,m) if (j+1)%m!=i])
def more(j):
    a,kind,s=j;g=J[f'{a}, {top}'];n=g['cells'];name=f'more_{a}_{kind}'
    if kind=='long':b=ring(int(round(1.5+(2.25+2*n)**.5)))
    else:x,e=f.typical((name+'_start',rand[a,top,'ours'][0],n,int(.45*g['sites']),s+50));assert e==0,e;b=open(f'{f.OUT}/typical_{x}.txt').readlines()[-1]# typical, with as many cells and less than half the sites: shorter across than any other
    x,e=f.typical((name,b,n,g['sites'],s));assert e==0,e;q=f.measure(open(f'{f.OUT}/typical_{x}.txt').readlines());return a,kind,dict(starts_at=float(f.measure([b])[0,2]),ends_at=float(np.exp(f.far(q).mean())),error_percent=100*float(f.mean([f.far(q[:75]),f.far(q[75:])])[1]))
M=list(pool.map(more,[(a,k,27125900+10*i+j) for i,a in enumerate(f.PRICES) for j,k in enumerate(('short','long'))]))
R['typical spaces from two more starts']={str(a):{k:v for b,k,v in M if b==a}|dict(the_scored_value=J[f'{a}, {top}']['distance']['typical'],ours=J[f'{a}, {top}']['distance']['ours']) for a in f.PRICES}
# ---- 3. how far along the way from typical to ordinary
R['ours, on the way from typical (0) to ordinary (1)']={str(a):{n:dict(cells=J[f'{a}, {n}']['cells'],way=J[f'{a}, {n}']['ours_over_typical'][0]/J[f'{a}, {n}']['ordinary_over_typical'],error=J[f'{a}, {n}']['ours_over_typical'][1]/J[f'{a}, {n}']['ordinary_over_typical']) for n in f.SIZES} for a in f.PRICES}
# ---- 4. does the quieter busiest site account for the greater distance? the slope is the one among typical spaces themselves
def slope(a):
    q=np.concatenate([f.measure(rand[a,top,s]) for s in('ours','ordinary')]);k=np.polyfit(f.busy(q),f.far(q),1)[0];g=J[f'{a}, {top}'];return dict(slope=float(k),lead_it_accounts_for=float(k*g['busiest_over_typical'][0]),lead=g['ours_over_typical'][0],reach_needed_in_spreads=float(-g['busiest_over_typical'][0]/f.busy(q).std()))
R['the busiest site and the lead']={str(a):slope(a) for a in f.PRICES}
# ---- 5. duration against the last two charters
def old(a,n):p,k=('four_dimensions/four.json','-8') if a==-8 else ('price_range/prices.json',str(a));d=json.load(open(f'{f.HERE}/../{p}'))['readings'][k]['duration'];i=f.SIZES.index(n);return d['errors'][i]/d['values'][i]
R['duration against what was found before']={str(a):{n:dict(percent_as_a_logarithm=100*float(np.log(J[f'{a}, {n}']['duration'][0]/J[f'{a}, {n}']['duration_known'])),in_standard_errors=float(np.log(J[f'{a}, {n}']['duration'][0]/J[f'{a}, {n}']['duration_known'])/((J[f'{a}, {n}']['duration'][1]/J[f'{a}, {n}']['duration'][0])**2+old(a,n)**2)**.5)) for n in f.SIZES} for a in f.PRICES}
# ---- 6. were the worlds settled, and does the lead depend on it? each scored run in fifths, at the largest size
def fifths(a):
    z=[f.ours(f'{a}_{top}_{t}') for t in(1,2)];P=[f.measure(x[0]) for x in z];g=J[f'{a}, {top}'];q=np.concatenate(P);X=lambda p:np.stack([np.log(p[:,0]/g['cells']),np.log(p[:,1]/g['sites'])],1);k=np.linalg.lstsq(np.c_[np.ones(len(q)),X(q)],f.far(q),rcond=None)[0]
    cut=lambda y:[round(float(v.mean()),2) for v in np.array_split(y,5)];return {f'world {i+1}':dict(rounds=cut(z[i][1]),lead_percent=cut(100*(f.far(P[i])-X(P[i])@k[1:]-np.log(g['distance']['typical'])))) for i in(0,1)}
R['duration and lead over typical, in fifths of each scored run, 16,000 cells']={str(a):fifths(a) for a in f.PRICES}
def ages(p,n):# rounds, by thousands of sweeps since the start was made
    r=[json.loads(l) for l in open(p)];k=np.array([x['sweep'] for x in r])-(r[-1]['stretched'] or 0);y=np.array([x['time'][1]*(n/x['N'])**.25 for x in r]);return {f'{l}-{l+20}':round(float(y[(k>=1000*l)&(k<1000*l+20000)].mean()),1) for l in range(0,200,20) if ((k>=1000*l)&(k<1000*l+20000)).any()}
if EARLIER:R['rounds by age in thousands of sweeps, short starts, 16,000 cells']={f'{a}, {w}':ages(p,top) for a in f.PRICES for w,p in(('earlier',f"{EARLIER[a!=-8]}/{a}_{top}_short.jsonl"),('now, world 1',f'{D}/{a}_{top}_1.jsonl'),('now, world 2',f'{D}/{a}_{top}_2.jsonl'))}
# ---- 7. what the lead would be in worlds as old as those of the last two charters. They were settled for longer, from two unlike starts, but never printed the number of sites in space, so this is done at a fixed number of cells
def late(a,n,after=120000):
    def get(p):r=[json.loads(l) for l in open(p)];z=r[-1]['stretched'] or 0;return np.array([[x['sweep']-z,x['warm'],x['instants'][2][0],x['instants'][2][1]] for x in r],float)
    now=[q[q[:,1]==0] for q in(get(f'{D}/{a}_{n}_{t}.jsonl') for t in(1,2))];old=[q[q[:,0]>(after if n>4000 else 40000)] for q in(get(f"{EARLIER[a!=-8]}/{a}_{n}_{t}.jsonl") for t in('short','long'))]
    z=np.concatenate(now+old);k=np.polyfit(np.log(z[:,2]),np.log(z[:,3]),1)[0];y=lambda q:100*(np.log(q[:,3])-k*np.log(q[:,2]));A,B=f.mean([y(q) for q in now]),f.mean([y(q) for q in old]);g=J[f'{a}, {n}'];l=100*g['ours_over_typical'][0]
    return dict(earlier_short_start_minus_long_start=float(y(old[0]).mean()-y(old[1]).mean()),read_too_long_by=A[0]-B[0],error=(A[1]**2+B[1]**2)**.5,lead_as_scored=l,lead_if_as_old=l-A[0]+B[0],ordinary_over_typical=100*g['ordinary_over_typical'],way_if_as_old=(l-A[0]+B[0])/(100*g['ordinary_over_typical']))
if EARLIER:R['the lead in percent, scored and as it would be in older worlds']={f'{a}, {n}':late(a,n) for a in f.PRICES for n in f.SIZES}
def level(a,n=top):# distance across space at its widest moment, at a fixed number of cells, by age in thousands of sweeps, in percent from the mean of the readings older than 120
    Q={}
    for w,p in(('earlier, short start',f"{EARLIER[a!=-8]}/{a}_{n}_short.jsonl"),('earlier, long start',f"{EARLIER[a!=-8]}/{a}_{n}_long.jsonl"),('now, world 1',f'{D}/{a}_{n}_1.jsonl'),('now, world 2',f'{D}/{a}_{n}_2.jsonl')):
        r=[json.loads(l) for l in open(p)];z=r[-1]['stretched'] or 0;Q[w]=np.array([[(x['sweep']-z)/1000,x['instants'][2][0],x['instants'][2][1]] for x in r if x['sweep']>z+4000],float)
    q=np.concatenate([x[x[:,0]>40] for x in Q.values()]);k=np.polyfit(np.log(q[:,1]),np.log(q[:,2]),1)[0];y=lambda x:100*(np.log(x[:,2])-k*np.log(x[:,1]));o=np.mean([y(x[x[:,0]>120]).mean() for w,x in Q.items() if 'earlier' in w])
    return {w:{f'{l}-{l+40}':round(float(y(x)[(x[:,0]>=l)&(x[:,0]<l+40)].mean()-o),1) for l in range(0,400,40) if ((x[:,0]>=l)&(x[:,0]<l+40)).sum()>4} for w,x in Q.items()}
if EARLIER:R['does the distance across space stop falling? 16,000 cells']={f'{a}, {w}':v for a in f.PRICES for w,v in level(a).items()}
t=lambda x:float(f'{x:.4g}') if isinstance(x,float) else {str(k):t(v) for k,v in x.items()} if isinstance(x,dict) else x
R=t(json.loads(json.dumps(R,default=float)));json.dump(R,open(f'{f.HERE}/after.json','w'),indent=1)
for k,v in R.items():
    print(k)
    for a,b in v.items():print('  ',a,json.dumps(b))
