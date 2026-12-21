from cluster import *
base=[158,159,160,161]
def group(name):
    if name=='field':
        # No phase memory is redrawn between treatments.
        for j in [128,256]:
            for arm,energy,seed in [('zero',0,0),('smooth',.1,0),('weak',.0001,0),
                                    ('static',.1,0),('seed',0,.25),('pair',.1,.25)]:
                if arm=='zero' and j==256:continue
                for i in base:
                    yield (i,arm,j,'free','fixed' if arm=='static' else 'live',energy,seed,
                           (j==256 and arm in ('smooth','pair')) or arm=='zero','-')
    if name=='bank':
        for j in (128,256):
            for i in base:
                for b in ['split','whole']:
                    for mode in ['live','fixed']:
                        yield (i,b+mode,j,b,mode,.1,0,False,'-')
    if name=='bath':
        for j in (128,256):
            for i in [152,153]+base:
                for k in ['bulk','pocket']:
                    yield (i,k,j,'free','live',0,0,j==256 and i in (152,158),k)
    if name=='control':
        for i in base:
            for arm,E,seed in [('inert',.1,0),('quiet',0,.25),('both',.1,.25)]:
                yield (i,arm,256,'free','mute',E,seed,False,'-')
def run(job):
    w,t=job
    i,arm,res,bank,mode,E,seed,rev,heat=t
    f=w/f'{arm}{i}_{res}'
    cmd=[w/'live',w/f'chart{i}',f,res,bank,mode,E,seed,16,int(rev),'-' if heat=='-' else w/f'{heat}{i}.heat']
    subprocess.run(list(map(str,cmd)),check=True)
    q,x,d,y,a,b=load(f);z=np.linalg.norm
    score=None
    if E and not seed:
        g=np.fromfile(w/f'chart{i}/ref').reshape(12,-1)
        score=float(z(y[:12]-a[2]*g)/z(y[:12]))
    print(i,arm,res,'error',score,'departed',sum(q[:,0]>0),'remaining',int(d[12,1]),int(d[-1,1]),
          'early',int(d[12,4]),'miss',int(d[12,5]),'balance',max(abs(d[:,8])),
          'reverse',None if b is None else max(b),flush=True)
if __name__=='__main__':
    w=Path(sys.argv[1]).resolve()
    jobs=[(w,z) for tag in sys.argv[2:] for z in group(tag)]
    with ProcessPoolExecutor(6) as pool:list(pool.map(run,jobs))
