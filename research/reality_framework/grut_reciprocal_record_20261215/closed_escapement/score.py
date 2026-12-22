"""Assign every verdict from the saved outputs and the committed forecast. Nothing is chosen here."""
from setup import *
w=Path(sys.argv[1]).resolve();o=w/'out';F=json.loads((here/'forecast.json').read_text());S={};G={}
def b(name):return np.load(o/(name+'.npz'))
def count(q,t):return int(((q['first']>=0)&(q['first']<=t)).sum())
def m(name):return np.loadtxt(o/(name+'.txt')),np.loadtxt(o/(name+'.pilots'))
def gate(name,ok,**d):G[name]=dict(passed=bool(ok),**d)
frac={}
for i in FRESH:
    S[i]={}
    for a in ARMS:
        q=b(f'{a}{i}');S[i][a]=dict(paths=len(q['first']),missed=[count(q,t) for t in TIMES],norm=float(q['norm']))
        frac[a,i]=count(q,END)/len(q['first'])
get=lambda a:[round(frac[a,i],4) for i in FRESH]
LOW=dict(original=.45,reversed=.15,light=.20,mismatched=.25);HIGH=dict(matched=.08,teeth=.04)
for a,x in LOW.items():gate(a,min(get(a))>=x,at_least=x,fractions=get(a))
for a,x in HIGH.items():gate(a,max(get(a))<=x,at_most=x,fractions=get(a))
gate('teeth_beat_matched',all(frac['teeth',i]<frac['matched',i] for i in FRESH))
# Counts of late pilots against two rival rules, pooled over the four charts.
c=lambda k:np.sum([F['charts'][str(i)][k] for i in FRESH],0);seen=np.sum([S[i]['original']['missed'] for i in FRESH],0)
gate('reset_law',(abs(c('reset')/seen-1)<=.2).all(),seen=seen,forecast=c('reset'),error=np.round(c('reset')/seen-1,3))
gate('drift_law_excluded',c('drift')[2]/seen[2]>=1.5,seen=seen,forecast=c('drift'))
# Five-leg paths, first return, real neighbours in the solver.
def table(key):
    r=np.zeros(4,int)
    for i in FIRST:
        t,p=m(f'm_first{i}');five=np.flatnonzero(p[:,2]==5);late=(p[five,3]>=0)&(p[five,4]==0);call=np.isin(five,F['charts'][str(i)][key])
        r+=[(call&late).sum(),(call&~late).sum(),(~call&late).sum(),(~call&~late).sum()]
    return r
x,y=table('five_first_miss'),table('five_first_miss_without_neighbours')
gate('five_leg',x[0]>=.8*(x[0]+x[1]) and x[0]>=.8*(x[0]+x[2]) and x[1]+x[2]<y[1]+y[2],with_neighbours=x,without=y,order='hit, false call, missed, clear')
# Full machine: counts again, ledger, heat, reversal.
M={}
for i in FULL:
    for a in('original','matched','teeth','reversed'):
        t,p=m(f'm_{a}{i}');z=p[:,3]>=0;l=p[:,2]==3;r=t[-1]
        M[f'{a}{i}']=dict(three_missed=int((z&l).sum()),three=int(l.sum()),five_missed=int((z&~l).sum()),five=int((~l).sum()),trips=int(r[12]),five_trips=int(r[13]),
            fewest_trips=int(r[14]),turned=int(r[15]),largest_B=r[16],pilots=r[2],spins=r[3],hands=r[4],drift=abs(t[:,1]).max(),norm=r[18])
    for k in(12,10,8):
        t,p=m(f'm_heat{i}_{k}');z=p[:,3]>=0;l=p[:,2]==3;r=t[-1]
        M[f'heat{i}_{k}']=dict(three_missed=int((z&l).sum()),three=int(l.sum()),five_missed=int((z&~l).sum()),trips=int(r[12]),five_trips=int(r[13]),heat=r[6],left_core=r[8]/r[6],
            over_gross=r[6]/(.5*r[12]),from_hands=-r[4]/r[6],pilots=r[2],spins=r[3],hands=r[4],drift=abs(t[:,1]).max(),norm=r[18])
f3=lambda k:M[k]['three_missed']/M[k]['three']
gate('machine_agrees',all(f3(f'original{i}')>=.45 and f3(f'matched{i}')<=.08 and f3(f'teeth{i}')<=.04 and f3(f'reversed{i}')>=.15 for i in FULL),
     fractions={k:round(f3(k),4) for k in M if 'heat' not in k})
gate('weak_heat_is_carried',all(f3(f'heat{i}_12')<=.04 for i in FULL),fractions=[f3(f'heat{i}_12') for i in FULL])
gate('strong_heat_breaks_timing',all(f3(f'heat{i}_8')>=.35 for i in FULL),fractions=[f3(f'heat{i}_8') for i in FULL])
gate('hands_do_not_pay_for_heat',all(M[f'heat{i}_8']['from_hands']<.5 for i in FULL),share=[M[f'heat{i}_8']['from_hands'] for i in FULL])
gate('heat_below_a_thousandth_of_repair',all(M[f'heat{i}_{k}']['over_gross']<1e-3 for i in FULL for k in(12,10,8)))
back=[np.loadtxt(o/f'm_back{i}.rev') for i in FULL]
gate('reverses',all(r[0]==0 and r[1:].max()<=1e-6 for r in back),largest=[r[1:].max() for r in back])
gate('energy',max(v['drift'] for v in M.values())<=2e-3 and max(v['norm'] for v in M.values())<=1e-7,largest=max(v['drift'] for v in M.values()))
same={a:int((b(f'{a}{FULL[0]}')['tripno']!=b(f'{a}{FULL[0]}_fine')['tripno']).sum()) for a in('matched','teeth')}
gate('step_converged',max(same.values())<=.02*S[FULL[0]]['matched']['paths'],changed=same)
long={f'{a}{i}':[count(b(f'{a}{i}_long'),t) for t in(900,1800,LONG)] for i in FULL for a in('matched','teeth')}
gate('teeth_last_longer',all(long[f'teeth{i}'][2]<=.5*long[f'matched{i}'][2] for i in FULL),counts=long)
size={f'{a}{i}_{s}':count(b(f'{a}{i}_{s}'),END) for i in FULL for s in SIZES[1:] for a in('original','matched','teeth')}
part_of=lambda k:size[k]/S[int(k.split('_')[0][-3:])]['matched']['paths']
gate('smaller_stock',all(part_of(f'original{i}_{s}')>=.6 and part_of(f'teeth{i}_{s}')<=x and size[f'teeth{i}_{s}']<size[f'matched{i}_{s}'] for i in FULL for s,x in((4096,.06),(2048,.10))),
     fractions={k:round(part_of(k),4) for k in size})
# The two demands carried over from the previous test. Both are expected to fail.
G['strict_service']=dict(passed=bool(all(M[f'teeth{i}']['three_missed']+M[f'teeth{i}']['five_missed']==0 and M[f'teeth{i}']['fewest_trips']>=5 for i in FULL)),expected=False)
stock={i:dict(unspent=float(reserve(w,i).sum()),repair_work=.5*M[f'teeth{i}']['trips']) for i in FULL}
G['seventy_percent_of_repair']=dict(passed=bool(all(M[f'heat{i}_{k}']['over_gross']>=.7 for i in FULL for k in(8,))),expected=False,stock=stock)
dump(here/'scores.json',dict(gates=G,three_leg=S,machine=M,long=long,sizes=size))
for k,v in G.items():print(('PASS ' if v['passed'] else 'FAIL ')+k,{a:(b.tolist() if hasattr(b,'tolist') else b) for a,b in v.items() if a!='passed'})
