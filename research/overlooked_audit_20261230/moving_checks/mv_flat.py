exec(open('mv_check.py').read().split("what=A[1]")[0])
import time;N=int(A[1]);s0=int(A[2]);t=time.time();D=[]
g=np.random.default_rng(50000+s0)
while time.time()-t<75:
    L=N**.25;U=g.random((N,4));b=L*np.exp(m.STRAIN*np.array([1.,-1,0,0])/2/2**.5);D.append(m.flat(U*b,b)['n']-m.flat(U*L,np.full(4,L))['n'])
D=np.array(D);f=2/N/m.STRAIN**2;print('places',N,'nets',len(D),'| cells, stretched less even: %.2f +- %.2f'%(D.mean(),D.std()/len(D)**.5),'| as resistance to strain, at the price 0.124: %.4f +- %.4f (old nets have about -0.07)'%(f*.124*D.mean(),f*.124*D.std()/len(D)**.5),flush=True)
