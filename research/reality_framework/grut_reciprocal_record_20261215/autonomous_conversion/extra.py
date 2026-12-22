"""Arms named in TEST_SPEC.md and SPIN_TEST.md that the committed drivers do not launch.
No-load limit, blocked gates, and the stretched pulse with finite spins."""
from conversion_inputs import *
from quantum import name,sizes
def blank(job):
    p,w,i,e,s,mode=job
    tag=f'{mode}{i}_{"cold" if e is None else e}_{s}'
    call([w/'thermal',chart(p,i)/'core',w/tag,s,settings(p,i)['raw'],0 if e is None else 2.**-e,900,mode,0])
    print('done',tag,flush=True)
def stretched(job):
    p,w,i,s=job
    call([w/'quantum',chart(p,i)/'core',w/name(i,s,6,48,10),48,settings(p,i)['raw'],w/f'tab{s}_6_48',s,22,10,6])
    print('done',name(i,s,6,48,10),flush=True)
if __name__=='__main__':
    p,w=args();charts=(169,162);every=len(sys.argv)==3
    if every or 'blank' in sys.argv:
        pool(blank,[(p,w,i,None,32,'odd') for i in charts]+[(p,w,i,e,32,'closed') for e in (8,12,16) for i in charts],4)
    if every or 'stretched' in sys.argv:pool(stretched,[(p,w,i,s) for s in sizes for i in charts],4)
