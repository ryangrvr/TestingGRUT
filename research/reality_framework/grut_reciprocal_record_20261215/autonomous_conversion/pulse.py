from conversion_inputs import *
from thermal import select
def label(i,begin,T,k,arm):return f'p{i}_{begin}_{T}_{k}_{arm}'
def probe(job):
    p,w,i,begin,T,k,arm,exponent,snap=job
    live=arm.startswith('live')
    state=w/(prefix(i,exponent,snap)+'.state') if begin and live else '-'
    name=label(i,begin,T,k,arm)
    call([w/'pulse',chart(p,i)/'core',w/name,k,settings(p,i)['raw'],
          2.**-exponent if live else 0,int(arm=='static'),begin,state,T])
    print(name,load(w,name)[-1,[1,3,6,7,12]],flush=True)
def jobs(p,w,mode):
    if mode=='early':e=16
    else:e=select(p,w)
    for k in (48,96):
        for i in [169,162]:
            for T in (5,10):
                if mode=='early':
                    for arm in ['cold','live','static']:yield p,w,i,0,T,k,arm,e,32
                if mode=='late':
                    for arm in ['cold','live']:yield p,w,i,849,T,k,arm,e,64
                    if k==96:yield p,w,i,849,T,k,'live32',e,32
                    if e!=16:yield p,w,i,0,T,k,'live',e,64
def target(p,w):
    from setup_chart import graph
    from band import quadrature
    for i in (169,162):
        g,_,_=graph(p.parent/'collect',i)
        assert np.array_equal(quadrature(g,5,lead=5),np.fromfile(chart(p,i)/'core/ref').reshape(12,-1))
        quadrature(g,10,lead=10).tofile(w/f'ref{i}')
if __name__=='__main__':
    p,w=args()
    if len(sys.argv)==3 or 'early' in sys.argv:
        build(w,'pulse');pool(probe,jobs(p,w,'early'),5)
    if len(sys.argv)==3 or 'late' in sys.argv:pool(probe,jobs(p,w,'late'),5)
