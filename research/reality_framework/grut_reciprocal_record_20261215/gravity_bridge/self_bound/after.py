"""Run after the score. python after.py scratch run|report   (needs the program built by bind.py run)
1. One of the eight shear costs, main liquid at 125 sites, came out 2.5 errors above zero. Repeat it with six more seeds.
2. The slow liquid missed its sound gate. Halve the mobility again, to 0.01, and ask the same questions."""
from bind import *
import bind
LIQ['slower']=dict(lam=.01,eps=2,warm=40);DENS['slower']=(.42,.47,.52,.57,.62,.68)
if __name__=='__main__':
    w=Path(sys.argv[1]);main=.568
    if sys.argv[2]=='run':
        c={f'more_{s}_{r}':{**base,**LIQ['main'],**size[125],'n':main,**shape[s]} for s in('rest','uniform') for r in range(6)}
        c|={f'eos_slower_64_{n}_{r}':dict(base,**LIQ['slower'],**size[64],n=n) for r in range(2) for n in DENS['slower']}
        sweep(w,c,26123000);n=round(float(fit(w,'slower',64)['density']),3);print('resting density',n,flush=True)
        c={f'at_slower_64_{s}_{r}':{**base,**LIQ['slower'],**size[64],'n':n,**v} for s,v in shape.items() for r in range(3)}
        c|={f'melt_slower_{s}_0':{**base,**LIQ['slower'],'N':108,'side':4,'n':n,'start':s,'noise':0 if s=='fcc' else .2,'walkers':90,'blocks':16} for s in('fcc','random')}
        sweep(w,c,26123100)
    else:
        a,b=pool(w,'more_rest'),pool(w,'more_uniform');new=(b[0]-a[0],float(np.hypot(a[1],b[1])));old=(lambda p,q:(q[0]-p[0],float(np.hypot(p[1],q[1]))))(pool(w,'at_main_125_rest'),pool(w,'at_main_125_uniform'))
        W=[1/new[1]**2,1/old[1]**2];both=((new[0]*W[0]+old[0]*W[1])/sum(W),sum(W)**-.5);e=fit(w,'slower',64);r=pool(w,'at_slower_64_rest');x={s:pool(w,f'at_slower_64_{s}') for s in('uniform','wave','twist')}
        cost={s:(x[s][0]-r[0],float(np.hypot(x[s][1],r[1]))) for s in x};cT=(cost['twist'][0]/(.125*I))**.5;eT=.5*cost['twist'][1]/(.125*I)/cT;cs=(.02*e['density']**2*e['curvature'])**.5;es=cs*float(np.hypot(.5*e['errors'][2]/e['curvature'],e['errors'][0]/e['density']))
        p,q=[load(w,f'melt_slower_{s}')[0] for s in('fcc','random')]
        out=dict(main_125_uniform=dict(scored=old,six_more_seeds=new,together=both),slower=dict(density=e['density'],energy=e['energy'],cost=cost,sound=[cs,es],tensor=[cT,eT],ratio=[cs/cT,cs/cT*float(np.hypot(es/cs,eT/cT))],memory=[p[-1,23],q[-1,23]],start_energy=[p[:,1].mean(),q[:,1].mean()]))
        (here/'after.json').write_text(json.dumps(out,indent=1,default=float)+'\n');print(json.dumps(out,default=float,indent=1))
