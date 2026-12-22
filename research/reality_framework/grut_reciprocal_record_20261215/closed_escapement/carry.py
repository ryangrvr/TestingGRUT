"""Run and score CARRY_TEST.md. Usage: carry.py scratch pulse_binary. Finished runs are kept."""
from setup import *
from concurrent.futures import ProcessPoolExecutor
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra
ARM=('original','matched','teeth');LAUNCH=(0,849);PULSE=(5,10);N=65536
w=Path(sys.argv[1]).resolve();o=w/'signal'
def build():
    o.mkdir(exist_ok=True)
    if not (o/'carry').exists():
        subprocess.run(['g++','-O3','-march=native','-std=c++17','-fno-math-errno','-fcx-limited-range','-ffp-contract=off',here/'carry.cpp','-o',o/'carry'],check=True)
def one(j):
    i,a,k,b,T=j;c=core(w,i);raw=info(w,i)['raw'];n=f'{a}{i}_{k}_{b}_{T}';f=o/n
    if f.with_suffix('.done').exists():return n
    if a=='ideal':v=[Path(sys.argv[2]).resolve(),c,f,k,raw,0,0,b,'-',T]
    else:
        matched,at,kappa,share=ARMS[a];p=parts(w,at,matched)
        v=[o/'carry',f,c,k,raw,w/'tables'/f'spin8192_24_{k}',8192,kappa,share,*p[3],*p[5],b,T]
    subprocess.run(list(map(str,v)),check=True);f.with_suffix('.done').touch();return n
def jobs():
    a=[(i,x,64,b,T) for b in LAUNCH[::-1] for i in FRESH for T in PULSE for x in ('original','matched','teeth','ideal')]
    return a+[(170,x,128,0,T) for T in PULSE for x in('teeth','ideal')]
def target(i):
    f=o/f'ref{i}'
    if not f.exists():
        sys.path[:0]=[str(here.parent/q) for q in('collective_backreaction','impedance_matched_return','phase_organized_cooling')]
        from setup_chart import graph
        from band import quadrature
        g=graph(w,i)[0];assert np.array_equal(quadrature(g,5,lead=5),np.fromfile(core(w,i)/'ref').reshape(12,-1))
        quadrature(g,10,lead=10).tofile(f)
    return i
def y(n):return np.fromfile(o/(n+'.y')).reshape(12,N)
norm=np.linalg.norm
def rel(a,b):return float(norm(a-b)/norm(b))
def score():
    R=[]
    for i in FRESH:
        f=core(w,i);a,b,_=np.fromfile(f/'edges',np.int32).reshape(-1,3).T;q=np.abs(np.fromfile(f/'points',np.int32).reshape(-1,3)).sum(1);c=q.argmin()
        far=dijkstra(csr_matrix((np.ones(len(a)),(a,b)),shape=(N,N)),directed=False,unweighted=True,indices=c)>=4
        inside=np.fromfile(f/'depth',np.int32)>=21;z=int((f/'size').read_text().split()[1]);ends=np.stack([a[z:],b[z:]],1)
        ref={5:np.fromfile(f/'ref').reshape(12,N)*info(w,i)['amplitude'],10:np.fromfile(o/f'ref{i}').reshape(12,N)*info(w,i)['amplitude']}
        for b0 in LAUNCH:
            for T in PULSE:
                I=y(f'ideal{i}_64_{b0}_{T}')
                for x in ARM:
                    n=f'{x}{i}_64_{b0}_{T}';Y=y(n);t=np.loadtxt(o/(n+'.txt'));l=np.loadtxt(o/(n+'.late'),ndmin=2);m=np.zeros(N,bool)
                    if l.size:m[ends[l[:,0].astype(int)].ravel()]=1
                    D=Y-I;s=norm(I[:,far])**2
                    R.append(dict(chart=i,launch=b0,pulse=T,arm=x,change=rel(Y[:,far],I[:,far]),at_late_ends=float((D[:,far&m]**2).sum()/s),elsewhere=float(np.sqrt((D[:,far&~m]**2).sum()/s)),
                        core=max(rel(r,v) for r,v in zip(ref[T][:,inside],Y[:,inside])),late_before=int(t[0,3]),late=len(l),ledger=float(abs(t[:,1]).max()),largest_B=float(t[-1,6])))
    G={};g=lambda k,ok,**d:G.__setitem__(k,dict(passed=bool(ok),**d))
    of=lambda x,b=None:[r for r in R if r['arm']==x and b in(None,r['launch'])];rms=lambda v:float(np.sqrt(np.mean([r['change']**2 for r in v])))
    H=of('teeth')
    g('strict_signal',max(r['change'] for r in H)<.001,largest=max(r['change'] for r in H),below=sum(r['change']<.001 for r in H),cases=len(H))
    g('core',max(r['core'] for r in H)<.1,largest=max(r['core'] for r in H))
    g('late_clock_improved',rms(of('teeth',849))<=.75*rms(of('original',849)),rms={x:[rms(of(x,b)) for b in LAUNCH] for x in ARM})
    v=[sum(r['at_late_ends'] for r in of('teeth',b))/sum(r['change']**2 for r in of('teeth',b)) for b in LAUNCH];g('damage_stays_local',min(v)>=.85,share=v)
    g('away_from_late_ends',max(r['elsewhere'] for r in H)<.004,largest=max(r['elsewhere'] for r in H))
    v=[rel(y(f'teeth170_128_0_{T}'),y(f'teeth170_64_0_{T}')) for T in PULSE];g('step',max(v)<.01,change=v)
    g('ledger',max(r['ledger'] for r in R)<1e-3,largest=max(r['ledger'] for r in R))
    dump(here/'carry.json',dict(gates=G,runs=R))
    for k,v in G.items():print(k,'PASS' if v['passed'] else 'FAIL',{a:b for a,b in v.items() if a!='passed'})
if __name__=='__main__':
    if 'score' in sys.argv:score()
    else:
        build()
        with ProcessPoolExecutor(4) as p:
            for z in p.map(target,FRESH):print('reference',z,flush=True)
            for z in p.map(one,jobs()):print(z,flush=True)
