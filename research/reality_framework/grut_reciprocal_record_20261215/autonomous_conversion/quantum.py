from conversion_inputs import *
sizes=[256,512,1024,2048,4096,8192]
def name(i,s,r,k,T):return f'finite{i}_{s}_{r}_{k}_{T}'
def run(job):
    p,w,i,s,r,k,n,T=job
    tag=name(i,s,r,k,T)
    call([w/'quantum',chart(p,i)/'core',w/tag,k,settings(p,i)['raw'],w/f'tab{s}_{r}_{k}',s,n,T,r])
    t=load(w,tag)
    print(tag,*(round(z,8) for z in t[-1,[0,1,4,5,6,7,14,15,16,17,18]]),flush=True)
if __name__=='__main__':
    p,w=args()
    if len(sys.argv)==3 or 'main' in sys.argv:
        build(w,'quantum')
        pool(run,[(p,w,i,s,6,32,900,0) for s in sizes[::-1] for i in (169,162)],6)
    if len(sys.argv)==3 or 'probe' in sys.argv:
        pool(run,[(p,w,i,s,6,48,17,5) for s in sizes for i in (169,162)],4)
    if len(sys.argv)==3 or 'refine' in sys.argv:
        pool(run,[(p,w,i,s,12,64,24,0) for s in [256,8192] for i in (169,162)],4)
