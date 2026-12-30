"""The draws with weight nought (long random box, draws 6(-), 7(+), 15(+)): index at several depths, same field, same probe."""
from lib import *
s,sg=int(sys.argv[1]),int(sys.argv[2]);t=time.time();box=(1.7,1.7,1.7,3.4);o=cx.world('chance',box);g=np.random.default_rng(71000+s);th=o.field(.4645,g)
V=np.prod(box);k=2*np.pi/box[3];h=(12/k**2/V)**.5;B=h*2**.5*o.D[:,0]*np.cos(k*o.x[:,3])*np.sinc(k*o.D[:,3]/2/np.pi)
o.kind='chance';out={}
for r in(6.,5.,4.,3.):
    out[r]=index(o,th+sg*B,r,True)
    if time.time()-t>75:break
print('draw',s,'probe',sg,'cells',o.n,'| depth: (index, distance of the kernel from a crossing)',{r:(a,round(b,3)) for r,(a,b) in out.items()},'%.0fs'%(time.time()-t),flush=True)
