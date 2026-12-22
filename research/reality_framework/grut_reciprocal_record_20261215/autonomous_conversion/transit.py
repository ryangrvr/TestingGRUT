"""Flat-section control of TRANSIT.md. Exponent None is the zero-coupling control."""
from conversion_inputs import *
def label(i,e,s,mode='run'):return f'transit_{mode}{i}_{"cold" if e is None else e}_{s}'
def run(job):
    p,w,i,e,s,t,mode=job
    name=label(i,e,s,mode if mode!='pulse' else f'pulse{t}')
    call([w/'transit',chart(p,i)/'core',w/name,s,settings(p,i)['raw'],0 if e is None else 2.**-e,t,mode])
    print('done',name,flush=True)
def select(p,w):
    """Strongest strength with five trips on every link and no turn or miss at 960 on both charts."""
    for e in [8,12,16]:
        a=[load(w,label(i,e,32))[960] for i in (169,162)]
        if all(x[19]==settings(p,i)['core_pilots'] and x[16]==x[17]==0 for x,i in zip(a,(169,162))):return e
    return 16
if __name__=='__main__':
    p,w=args();charts=(169,162);every=len(sys.argv)==3
    if every or 'scan' in sys.argv:
        build(w,'transit')
        pool(run,[(p,w,i,e,32,960,'run') for e in (None,16,12,8) for i in charts],4)
    if every or 'check' in sys.argv:
        pool(run,[(p,w,i,8,32,18,'reverse') for i in charts]+[(p,w,i,8,32,960,'closed') for i in charts]+
             [(p,w,i,None,64,60,'pair') for i in charts],4)
    if every or 'fine' in sys.argv:
        e=select(p,w)
        pool(run,[(p,w,i,x,64,960,'run') for i in charts for x in (e,None)],4)
        pool(run,[(p,w,i,x,s,T,'pulse') for s in (96,48) for i in charts for T in (5,10) for x in (e,None)],4)
