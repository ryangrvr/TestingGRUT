from conversion_inputs import *
def run(job):
    p,w,i,e,s,t,mode,reverse=job
    name=prefix(i,e,s,mode)+('_rev' if reverse else '')
    call([w/'thermal',chart(p,i)/'core',w/name,s,settings(p,i)['raw'],2.**-e,t,mode,int(reverse)])
    a=load(w,name)[-1]
    print(name,' '.join('%.6g'%v for v in a[[1,2,6,8,16,17,18,19,20]]),flush=True)
def select(p,w):
    for e in [8,12,16]:
        if all(load(w,prefix(i,e,32))[-1,19]==settings(p,i)['core_pilots'] and
               sum(load(w,prefix(i,e,32))[-1,16:18])==0 for i in (169,162)):return e
    return 16
if __name__=='__main__':
    p,w=args()
    if len(sys.argv)==3 or 'scan' in sys.argv:
        build(w,'thermal')
        pool(run,[(p,w,i,e,32,900,'odd',False) for e in [16,12,8] for i in [169,162]],6)
    if len(sys.argv)==3 or 'fine' in sys.argv:
        e=select(p,w);print('refine',e,flush=True)
        pool(run,[(p,w,i,e,64,900,'odd',False) for i in [169,162]])
    if len(sys.argv)==3 or 'check' in sys.argv:
        pool(run,[(p,w,i,8,32,18,'odd',True) for i in (169,162)]+
            [(p,w,i,8,32,72,'cos',False) for i in (169,162)])
