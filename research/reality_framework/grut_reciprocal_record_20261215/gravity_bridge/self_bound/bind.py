"""python bind.py scratch run|score   About 20 minutes on four cores. Cases, seeds and gates are fixed in TEST.md."""
import json,subprocess,sys
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import numpy as np
here=Path(__file__).resolve().parent;sys.path.insert(0,str(here.parent/'flowing'))
from frozen import cubic,zero,zerow
I=1.7;ROOT=2**.5;SEED=26122600
base=dict(w0=6.2,Rw=1.8,Ru=1.8,block=1,tau=.02,B=.3,A=1.8,Ra=2.2,noise=.2,start='random',Q=6)
LIQ=dict(main=dict(lam=.1,eps=2,warm=10),weak=dict(lam=.1,eps=1,warm=10),slow=dict(lam=.02,eps=2,warm=30))
DENS=dict(main=(.48,.53,.58,.63,.68,.74),weak=(.42,.47,.52,.57,.62,.68),slow=(.42,.47,.52,.57,.62,.68))
shape=dict(rest={},uniform=dict(t=1.),wave=dict(t=ROOT,wave=1),twist=dict(twist=.5))
size={64:dict(N=64,side=4,walkers=130,blocks=16),125:dict(N=125,side=5,walkers=110,blocks=14)}
radius=lambda N:(3*N/(4*np.pi*.6))**(1/3)
def first():
    c={}
    for r in range(3):
        for k in LIQ:
            for n in DENS[k]:c[f'eos_{k}_64_{n}_{r}']=dict(base,**LIQ[k],**size[64],n=n)
    for r in range(2):
        for n in DENS['main'][:5]:c[f'eos_main_125_{n}_{r}']=dict(base,**LIQ['main'],**size[125],n=n)
    for n in(.3,.6,1.):c[f'none_{n}_0']=dict(base,lam=.1,eps=0,warm=10,**size[64],n=n)
    return c
def second(rest):
    c={}
    for k,N,reps in(('main',64,4),('main',125,3),('weak',64,4),('slow',64,4)):
        for s,v in shape.items():
            if s=='twist' and N==125:continue
            for r in range(reps):c[f'at_{k}_{N}_{s}_{r}']={**base,**LIQ[k],**size[N],'n':rest[k],**v}
    for k in('main','weak'):
        for s in('rest','uniform','wave'):
            for r in range(2):c[f'frozen_{k}_{s}_{r}']={**base,**LIQ[k],**size[64],'lam':.0005,'n':rest[k],'start':'cubic','noise':0,'warm':5,**shape[s]}
    for k in('main','slow'):
        for st in('fcc','random'):c[f'melt_{k}_{st}_0']={**base,**LIQ[k],'N':108,'side':4,'n':rest[k],'start':st,'noise':0 if st=='fcc' else .2,'walkers':90,'blocks':16}
    drop=lambda N,w,b,**v:{**base,'lam':.1,'eps':2,'open':1,'N':N,'side':4 if N<65 else 6,'n':.6,'kap':5,'Rd':radius(N)-.4,'warm':15,'walkers':w,'blocks':b,**v}
    for N,w,reps in((32,600,3),(64,300,3),(128,200,4)):
        for r in range(reps):c[f'drop_{N}_{r}']=drop(N,w,14)
    for r in range(2):c[f'guess_64_{r}']=drop(64,300,14,Rd=radius(64)-.1,kap=8,A=1.4)
    c['frozendrop_64_0']=drop(64,130,14,lam=.0005,start='cubic',noise=0,warm=3,Rd=3.5)
    for r in range(3):c[f'half_main_64_rest_{r}']={**base,**LIQ['main'],**size[64],'n':rest['main'],'tau':.01}
    return c
def go(a):
    w,k,j=a;f=w/f'{k}.txt'
    if not f.exists():
        o=subprocess.run([w/'bound']+[f'{x}={y}' for x,y in j.items()],capture_output=True,text=True);assert o.returncode==0 and len(o.stdout.splitlines())==j['blocks'],(k,o.stderr);f.write_text(o.stdout)
    return k
def sweep(w,C,start):
    for i,k in enumerate(C):C[k]['seed']=start+i
    with ThreadPoolExecutor(4) as p:
        for k in p.map(go,[(w,k,j) for k,j in C.items()]):print(k,flush=True)
def load(w,p):return [np.loadtxt(f) for f in sorted(w.glob(p+'_[0-9].txt'))]
def pool(w,p):
    m=[]
    for d in load(w,p):
        e=d[:,1];q=len(e)//4;m+=[e[len(e)-(i+1)*q:len(e)-i*q].mean() for i in range(4)]
    m=np.array(m);return m.mean(),m.std(ddof=1)/len(m)**.5
def fit(w,k,N):# cubic through e(n), weighted; errors by resampling
    n=np.array(DENS[k][:5] if N==125 else DENS[k]);v=np.array([pool(w,f'eos_{k}_{N}_{x}') for x in n]);c=n.mean()
    def one(y):
        p=np.polyfit(n-c,y,3,w=1/v[:,1]);g=np.linspace(n[0],n[-1],4001);f=np.polyval(p,g-c);i=f.argmin();return g[i],f[i],np.polyval(np.polyder(p,2),g[i]-c),0<i<4000
    a=one(v[:,0]);r=np.random.default_rng(1);b=np.array([one(v[:,0]+v[:,1]*r.standard_normal(len(n))) for _ in range(400)])
    return dict(density=a[0],energy=a[1],curvature=a[2],inside=bool(a[3]),errors=b[:,:3].std(0).tolist(),scan=np.c_[n,v].tolist())
def score(w):
    out={};g={};eos={k:fit(w,k,64) for k in LIQ};eos['main_125']=fit(w,'main',125);rest={k:round(float(eos[k]['density']),3) for k in LIQ};out['equation_of_state']=eos
    v=[pool(w,f'none_{n}') for n in(.3,.6,1.)];g['no_binding_no_rest']=dict(passed=bool(0<v[0][0]<v[1][0]<v[2][0]),energy=[x[0] for x in v])
    g['finds_rest']=dict(passed=all(e['inside'] and e['energy']<-5*e['errors'][1] and e['curvature']>3*e['errors'][2] for e in eos.values()),density={k:e['density'] for k,e in eos.items()},energy={k:e['energy'] for k,e in eos.items()})
    a,b=eos['main'],eos['main_125'];g['larger_box_agrees']=dict(passed=bool(abs(b['density']/a['density']-1)<=.06 and abs(b['energy']/a['energy']-1)<=.03),density=b['density']/a['density']-1,energy=b['energy']/a['energy']-1)
    fz={}
    for k in('main','weak'):
        r=pool(w,f'frozen_{k}_rest')
        for s in('uniform','wave'):x=pool(w,f'frozen_{k}_{s}');fz[k,s]=(x[0]-r[0],float(np.hypot(x[1],r[1])))
    g['frozen_pays']=dict(passed=min(x[0]-2*x[1] for x in fz.values())>=.2,cost={f'{a} {b}':x for (a,b),x in fz.items()})
    cost={}
    for k,N in(('main',64),('main',125),('weak',64),('slow',64)):
        r=pool(w,f'at_{k}_{N}_rest');y=cubic(round(N**(1/3)));L=(N/rest[k])**(1/3)
        for s in('uniform','wave'):
            x=pool(w,f'at_{k}_{N}_{s}');d,e=x[0]-r[0],float(np.hypot(x[1],r[1]));ref=fz['weak' if k=='weak' else 'main',s][0];z=zerow(y,L,ROOT,6.2,1.8) if s=='wave' else zero(y,L,1.,6.2,1.8)
            cost[f'{k} {N} {s}']=dict(cost=d,error=e,share_of_frozen_with_two_errors=(abs(d)+2*e)/ref,share_of_pinned_waves_with_two_errors=(abs(d)+2*e)/(z-zero(y,L,0,6.2,1.8)),gap_below=(2*max(0,d+2*e)/I)**.5)
    g['flows_at_rest']=dict(passed=max(x['share_of_frozen_with_two_errors'] for x in cost.values())<=.10,largest=max(x['share_of_frozen_with_two_errors'] for x in cost.values()));out['cost']=cost
    m={};ok=True
    for k in('main','slow'):
        p,q=[load(w,f'melt_{k}_{s}')[0] for s in('fcc','random')];m[k]=dict(memory=[p[-1,23],q[-1,23]],energy=[p[:,1].mean(),q[:,1].mean()]);ok&=abs(p[-1,23]-q[-1,23])<=.1 and abs(p[:,1].mean()/q[:,1].mean()-1)<=.02
    g['crystal_melts']=dict(passed=bool(ok),**m)
    D={N:pool(w,f'drop_{N}') for N in(32,64,128)};S={N:np.mean([d[3:,19:23].mean(0) for d in load(w,f'drop_{N}')],0) for N in D}
    st=[(D[a][0]-D[b][0],float(np.hypot(D[a][1],D[b][1]))) for a,b in((32,64),(64,128))];loose=max(s[2] for s in S.values())
    g['droplets_hold']=dict(passed=bool(D[32][0]<0 and all(x>2*e for x,e in st) and loose<=.02),energy={str(N):x for N,x in D.items()},loose=loose,radius={str(N):s[0] for N,s in S.items()},core_density={str(N):s[1] for N,s in S.items()})
    x=np.array([N**(-1/3) for N in D]);p=np.polyfit(x,[D[N][0] for N in D],1,w=[1/max(.01,D[N][1]) for N in D]);g['droplets_point_to_rest']=dict(passed=bool(abs(p[1]/a['energy']-1)<=.10 and p[0]>0),limit=p[1],surface=p[0],ratio=p[1]/a['energy'])
    mem=[float(np.mean([d[-1,23] for d in load(w,f'drop_{N}')])) for N in D];fm=float(load(w,'frozendrop_64')[0][-1,23]);g['droplets_flow']=dict(passed=max(mem)<=.3 and fm>=.8,memory=mem,frozen=fm)
    sp={}
    for k in LIQ:
        e=eos[k];r,x=pool(w,f'at_{k}_64_rest'),pool(w,f'at_{k}_64_twist');Y=(x[0]-r[0])/(.5*I*.25);cT=Y**.5;eT=.5*float(np.hypot(x[1],r[1]))/(.5*I*.25)/cT;cs=(2*LIQ[k]['lam']*e['density']**2*e['curvature'])**.5;es=cs*np.hypot(.5*e['errors'][2]/e['curvature'],e['errors'][0]/e['density'])
        sp[k]=dict(sound=cs,sound_error=es,tensor=cT,tensor_error=eT,ratio=cs/cT,ratio_error=cs/cT*float(np.hypot(es/cs,eT/cT)),bulk_modulus=e['density']**3*e['curvature'])
    g['sound_can_be_slower']=dict(passed=bool(sp['slow']['ratio']+sp['slow']['ratio_error']<1),ratio=sp['slow']['ratio'],error=sp['slow']['ratio_error']);out['speeds']=sp
    r,h=pool(w,'at_main_64_rest'),pool(w,'half_main_64_rest');q=pool(w,'guess_64');g['method']=dict(passed=bool(abs(h[0]-r[0])<=.02 and abs(q[0]-D[64][0])<=.05),half_step=h[0]-r[0],other_guess=q[0]-D[64][0])
    out['vacuum_energy']={k:dict(density_times_energy=e['density']*e['energy'],chemical_potential=e['energy'],after_subtracting_mu_n=0.) for k,e in eos.items()};out['gates']=g
    (here/'bind.json').write_text(json.dumps(out,indent=1,default=float)+'\n')
    for k,v in g.items():print(k,'PASS' if v['passed'] else 'FAIL',json.dumps({a:b for a,b in v.items() if a!='passed'},default=float))
    for k in('cost','speeds','vacuum_energy'):print(k,json.dumps(out[k],default=float))
if __name__=='__main__':
    w=Path(sys.argv[1]);w.mkdir(parents=True,exist_ok=True)
    if sys.argv[2]=='run':
        subprocess.run(['g++','-O3','-march=native','-ffast-math','-std=c++17',here/'bound.cpp','-o',w/'bound'],check=True)
        sweep(w,first(),SEED);rest={k:round(float(fit(w,k,64)['density']),3) for k in LIQ};print('resting densities',rest,flush=True);sweep(w,second(rest),SEED+200)
    else:score(w)
