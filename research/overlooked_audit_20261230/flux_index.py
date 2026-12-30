from lib import *
kind=sys.argv[1];box=eval(sys.argv[2]);seed=int(sys.argv[3]) if len(sys.argv)>3 else 1
t=time.time();o=world(kind,box,seed)
for pl in (((0,1),(2,3)),((0,1),(2,3),-1),((0,2),(1,3))):
    s=pl[2] if len(pl)>2 else 1
    th=flux(o,*pl[0],1)+flux(o,*pl[1],s);th,f=relax(o,th)
    g=abs(arg(o.F@th)-f).max()
    print(kind,box,seed,'cells',o.n,'planes',pl,'| least action x alpha: c = %.4f'%c_of(o,f),'(pi = 3.1416) largest turn %.2f'%abs(f).max(),'branch ok %.0e'%g,'| index at depth',{r:index(o,th,r) for r in(1.,2.,3.,4.,5.,6.,7.,8.,9.)},'%.0fs'%(time.time()-t),flush=True)
