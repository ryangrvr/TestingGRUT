exec(open('mv_check.py').read().split("what=A[1]")[0])
rho=float(A[1]);R=[]
for s in range(26):
    g=np.random.default_rng(700+s);N=12;L=N**.25;o=m.flat(g.random((N,4))*L,np.full(4,L));t=g.random(4);R.append((o['n'],m.weight(o,t,rho)))
R=np.array([r for r in R if np.isfinite(r[1])]);n,w=R.T;b,a=np.polyfit(n,w,1)
print('depth',rho,'nets',len(R),'| weight for each cell %.3f'%(w/n).mean(),'| price of one more cell (slope) %.3f'%b,'| scatter left over per net %.2f'%(w-a-b*n).std(),flush=True)
