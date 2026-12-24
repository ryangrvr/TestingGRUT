"""Do spaces that can be built in more ways lie farther across? And is it the price of sites, or writing once, that makes it so?
python ways.py scratch power        what the rule would say, and how often. writes power.json here, before the freeze
python ways.py scratch run          the spaces, each as often as there are ways to build it, and typical spaces with the same counts
python ways.py scratch score        writes ways.json here"""
import sys,os,json,subprocess
import numpy as np
from collections import Counter
from concurrent.futures import ThreadPoolExecutor as Pool
HERE=os.path.dirname(os.path.abspath(__file__));LAST=f'{HERE}/../shortcuts';OUT=os.path.abspath(sys.argv[1]);MODE=sys.argv[2];QUICK=os.environ.get('QUICK');os.makedirs(OUT,exist_ok=True)
# the two spaces of the last test that had no lottery: cells, sites, price of sites, name there, shortest and longest past, sweeps to settle, readings and independent runs, each with writing once and without it
SIZES={'-8':(474,82,-8,'no lottery, 4000',500,2000,2000000,(300,80),(8,24)),'-5.5':(712,121,-5.5,'no lottery, -5.5, 8000',700,2800,3000000,(300,100),(6,16))}
if QUICK:SIZES={'-8':(100,24,-8,'no lottery, 4000',100,300,20000,(20,20),(4,4)),'-5.5':(120,28,-5.5,'no lottery, -5.5, 8000',120,360,20000,(20,20),(4,4))}
ARMS={'as the rule has it':(1,1,1.41),'price of sites off':(0,1,1.64),'writing once off':(1,0,2.05),'both off':(0,0,2.21)}# price kept, writing once, first guess at the price of cells
EVERY=100 if QUICK else 10000
def plan():
    J=[];s=1 if QUICK else 27126200
    for z,(n,m,a,_,lo,hi,warm,R,runs) in SIZES.items():
        for k,(p,o,kc) in ARMS.items():
            for r in range(runs[1-o]):s+=1;J.append((f'{z}_{k}_{r}',dict(cells=n,sites=m,past=hi,least=lo,ka=a*p,once=o,kc=kc,over=(1,2.5)[r%2],warm=warm,every=EVERY,readings=R[1-o],seed=s)))
        for r in range(2):s+=1;J.append((f'{z}_typical_{r}',dict(cells=n,sites=m,past=0,over=(1,2.5)[r],warm=2000 if QUICK else 20000,every=60,readings=R[0],seed=s)))
    return J
def go(j):
    with open(f'{OUT}/{j[0]}.txt','w') as o,open(f'{OUT}/{j[0]}.err','w') as e:return j[0],subprocess.run([f'{OUT}/ways']+[f'{a}={b}' for a,b in j[1].items()],stdout=o,stderr=e).returncode
def read(name):# for each reading: cells, sites, 100 log of the distance, cells at the busiest site, cells in the past, sites sealed in it
    l=open(f'{OUT}/{name}.txt').readlines();o=subprocess.run([f'{OUT}/measure'],input=''.join(l),capture_output=True,text=True,check=True).stdout.splitlines();q=np.array([list(map(float,x.split())) for x in o]);e=[x.split() for x in open(f'{OUT}/{name}.err')];p=np.array([list(map(int,x)) for x in e if len(x)==2 and x[0].isdigit()]);assert len(q)==len(l)==len(p)
    return np.c_[q[:,:2],100*np.log(q[:,2]),q[:,3],p],int([x for x in e if x[0]=='ends'][0][4]),float([x for x in e if x[0]=='prices'][0][8])
def mean(x):x=np.array(x,float);return float(x.mean()),float(x.std(ddof=1)/len(x)**.5)# over independent runs
# ---- the frozen rule. Leads in points: 100 times the logarithm of ours over typical
def tracks(x,e):return 'yes' if x-1>3*e else 'the other way' if -x-1>3*e else 'no' if abs(x)+2*e<1 else 'unclear'
def part(x,e):# x: share of the lead that is left with a part off. The same bands as in the last test
    if e>.25:return 'unclear'
    if x+2*e<.5:return 'needed'
    if x-2*e>1 and x>=1.25:return 'works against'
    if x>=.8:return 'not needed'
    return 'helps' if x+2*e<1 else 'unclear'
def joint(a,b):return a if a==b else 'helps' if {a,b}=={'needed','helps'} else 'not needed' if {a,b}=={'not needed','works against'} else 'unclear'
APART=(3,2)# points: how far two unlike starts may lie apart, without writing once and with it. A part that fails this is unclear
def headline(ok,t,p):
    if not ok:return 'not decided: a check failed'
    if t!='yes':return {'no':'ruled out: more ways to be built does not go with farther across','the other way':'ruled out: more ways to be built goes with less far across'}.get(t,'unclear')
    a,b,c=(p[k] for k in('price of sites off','writing once off','both off'));free=('not needed','works against');need=('needed','helps')
    s='more ways to be built goes with farther across'
    if a in free and b in free and c in free:return s+', and neither the price nor writing once is needed for it'
    if a in need and b in free:return s+', because of the price of sites'
    if b in need and a in free:return s+', because of writing once'
    if a in need and b in need:return s+', and it takes both the price and writing once'
    return s+'; which part does it is unclear'
def score():
    import exact
    small=exact.small(5 if QUICK else 7);E=exact.all_arms(f'{OUT}/ways',steps=2000000 if QUICK else 20000000)[1];H=json.load(open(f'{HERE}/../holding/hold.json'))['readings'];R={};L={};S={}
    with Pool(4) as p:Q={j[0]:x for j,x in zip(plan(),p.map(lambda j:read(j[0]),plan()))}
    for z,(n,m,a,old,lo,hi,_,_,runs) in SIZES.items():
        t=[Q[f'{z}_typical_{r}'][0][:,2] for r in(0,1)];T=(t[0].mean()+t[1].mean())/2;te=max(abs(t[0].mean()-t[1].mean())/2,(t[0].var()/len(t[0])+t[1].var()/len(t[1]))**.5)
        R[z]=dict(cells=n,sites=m,typical=dict(steps=float(np.exp(T/100)),error_in_points=float(te),starts_apart=float(t[0].mean()-t[1].mean()),against_the_last_test=float(T-100*np.log(H[old]['distance']['typical']))),lead_of_whole_histories_in_the_last_test=H[old]['lead'],arms={})
        for k in ARMS:
            q=[Q[f'{z}_{k}_{r}'] for r in range(runs[1-ARMS[k][1]])];x=[v[0][v[0][:,4]>=(lo+hi)/2,2].mean()-T for v in q]# only pasts from the longer half of the range
            l,e=mean(x);L[z,k]=(l,(e*e+te*te)**.5);cut=np.linspace(lo,hi,5);al=np.concatenate([v[0] for v in q])
            R[z]['arms'][k]=dict(lead=L[z,k],each_run=[float(v) for v in x],starts_apart=float(np.mean(x[::2])-np.mean(x[1::2])),error_of_that=float((np.var(x[::2],ddof=1)/len(x[::2])+np.var(x[1::2],ddof=1)/len(x[1::2]))**.5),halves_apart=float(np.mean([np.mean(v[0][:len(v[0])//2,2])-np.mean(v[0][len(v[0])//2:,2]) for v in q])),
                by_length_of_the_past=[dict(cells=[float(cut[i]),float(cut[i+1])],lead=float(al[(al[:,4]>=cut[i])&(al[:,4]<=cut[i+1]),2].mean()-T),readings=int(((al[:,4]>=cut[i])&(al[:,4]<=cut[i+1])).sum())) for i in range(4)],ends_reached_by_each_run=[v[1] for v in q],price_of_cells=float(np.mean([v[2] for v in q])),sites_sealed=float(al[:,5].mean()),busiest_site=float(al[:,3].mean()))
        F,s=L[z,'as the rule has it'];S[z]={k:dict(share_left=L[z,k][0]/F,error=((L[z,k][1]/F)**2+(L[z,k][0]*s/F**2)**2)**.5) for k in list(ARMS)[1:]}
        for k,v in S[z].items():v['answer']=part(v['share_left'],v['error']) if abs(R[z]['arms'][k]['starts_apart'])<=APART[ARMS[k][1]] else 'unclear'
    A,B=SIZES;t=[tracks(*L[z,'as the rule has it']) for z in SIZES];t=t[0] if t[0]==t[1] else 'unclear';P={k:joint(S[A][k]['answer'],S[B][k]['answer']) for k in list(ARMS)[1:]}
    full=[R[z]['arms']['as the rule has it'] for z in SIZES]
    g={'1 the sampler matches the exact count of every past of up to six cells, in all four cases':all(v['agree']==v['compared'] for v in E.values()),
        '2 the runs have settled: with the rule as it is, two unlike starts agree within 2 points':all(abs(x['starts_apart'])<=APART[1] for x in full),
        '3 typical spaces are the same as in the last test, within 1 point, and from two unlike starts':all(abs(R[z]['typical'][k])<=1 for z in SIZES for k in('starts_apart','against_the_last_test')),
        '4 the price of cells is the one the grown worlds had, within 0.05':all(abs(x['price_of_cells']-y)<=.05 for x,y in zip(full,GROWN))}
    r=small['with the price of sites']['share_where_more_ways_goes_with_farther']
    return dict(gates={k:bool(v) for k,v in g.items()},verdict=headline(all(g.values()),t,P),more_ways_goes_with_farther=t,parts=P,smallest_spaces=dict(answer='more ways, farther' if r>=.6 else 'more ways, less far' if r<=.4 else 'no clear order',**small),share_left=S,readings=R,exact=E)
GROWN=(1.365,1.414)# the mean of the two worlds of the last test without a lottery, at -8 with 4,000 cells and at -5.5 with 8,000
STRAY={'-8':(.6,.6,1.8,2.1),'-5.5':(.8,1.,1.8,2.1)}# points: how far one run strays from the next in the pilots, for each of the four cases
def chances():
    rng=np.random.default_rng(3);k=20000;out={};E={z:[v/SIZES[z][8][i//2]**.5 for i,v in enumerate(STRAY[z])] for z in SIZES}
    for F in(0,.5,1,1.5,2,3):
        c=Counter()
        for _ in range(k):a,b=(tracks(rng.normal(F,e[0]),e[0]) for e in E.values());c[a if a==b else 'unclear']+=1/k
        out[f'lead really {F}']={v:round(x,3) for v,x in c.items() if x>.0005}
    for F in(2,3,4):
        for x in(0,.25,.5,.8,1):
            for i,name in((1,'price of sites off'),(2,'writing once off')):
                c=Counter()
                for _ in range(k):
                    z=[]
                    for e in E.values():a,b=rng.normal(x*F,e[i]),rng.normal(F,e[0]);z.append(part(a/b,((e[i]/b)**2+(a*e[0]/b**2)**2)**.5))
                    c[joint(*z)]+=1/k
                out[f'{name}, lead {F}, share really left {x}']={v:round(y,3) for v,y in c.items() if y>.0005}
    return out
if __name__=='__main__':
    for o,s in(('ways',f'{HERE}/ways.cpp'),('measure',f'{LAST}/measure.cpp')):
        if MODE!='power' and not os.path.exists(f'{OUT}/{o}'):subprocess.run(['g++','-O3','-march=native','-std=c++17','-w','-o',f'{OUT}/{o}',s],check=True)
    if MODE=='power':R=chances();json.dump(R,open(f'{HERE}/power.json','w'),indent=1);print(json.dumps(R,indent=1))
    if MODE=='run':
        with Pool(4) as p:print('failed runs:',[x for x in p.map(go,sorted(plan(),key=lambda j:-j[1]['cells']*(j[1]['past']>0)*(j[1]['warm']+j[1]['every']*j[1]['readings']))) if x[1]])
    if MODE=='score':
        R=score();t=lambda x:float(f'{x:.5g}') if isinstance(x,float) else {str(k):t(v) for k,v in x.items()} if isinstance(x,dict) else [t(v) for v in x] if isinstance(x,(list,tuple)) else x
        json.dump(t(R),open(f'{HERE}/ways.json' if not QUICK else f'{OUT}/ways.json','w'),indent=1);print(json.dumps(dict(gates=R['gates'],verdict=R['verdict'],parts=R['parts']),indent=1))
