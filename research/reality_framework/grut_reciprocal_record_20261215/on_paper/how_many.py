"""How many disturbances run with the speed of light in a calm world? One goes once round the pitch w = k and counts. For BY_ITSELF.md, section 7. Exact but for rounding, a minute.    python how_many.py"""
import sys;sys.argv=['x','n'];import rings_by_itself as g;np=g.np
from multiprocessing import Pool
def count(j):# the frame that takes out the mere moving of places is held fixed on the circle. Then the sum counts whole numbers
    kind,n,s,k,rad=j;same=kind=='same shape';o=g.r.cells(n,s,g.r.EUC) if same else g.loose_world(n,s);u=np.random.default_rng(s).normal(size=3);u*=k/np.linalg.norm(u);Q=lambda w:np.append(u,1j*w);sh=g.shift if same else g.loose_shift;R,L=sh(o,Q(k)),sh(o,-Q(k)).conj();e=R.shape[1];N=12;t=0;h=1e-4
    for a in range(N):
        z=rad*np.exp(2j*np.pi*(a+.5)/N);w=k+z
        if same:M,D=g.law(o,Q(w))
        else:M=g.loose_law(o,Q(w));D=(g.loose_law(o,Q(w+h))-g.loose_law(o,Q(w-h)))/2/h
        t+=np.sum(np.linalg.inv(np.block([[M,L],[R.conj().T,np.zeros((e,e))]]))[:len(M),:len(M)].T*D)*z/N
    return kind,n,s,k,rad,complex(np.round(t,4))
if __name__=='__main__':
    J=[('same shape',8,1201,.4,.15),('same shape',12,1202,.4,.15),('same shape',16,1203,.4,.15),('same shape',8,1204,.8,.4),('same shape',12,1205,.8,.4),('loose',8,1301,.4,.15),('loose',8,1302,.4,.15),('loose',8,1303,.8,.4)]
    with Pool(4) as p:
        for x in p.imap(count,J):print(x[0],'places',x[1],'world',x[2],'wave',x[3],'circle',x[4],'| how many inside:',x[5],flush=True)
