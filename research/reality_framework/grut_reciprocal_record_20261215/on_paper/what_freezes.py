"""What does matter's weight hang on, and could the carriers of force undo it? After the scores of THE_MOVING_WORLD.md, and no test. Flat nets of 12 places.   python what_freezes.py   writes what_freezes.json"""
import sys,os,json
sys.argv=['x','n'];HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE)
import moving as m;np=m.np
from multiprocessing import Pool
def carrier(o):# one carrier of force like light: half the logarithm of all that costs something when the angles on the pieces tremble
    W={}
    for p,(c1,i1,c2,i2,co1,co2,_) in enumerate(o.P):
        for t in m.it.combinations(range(4),3):u=(c1,tuple(sorted(co1[x] for x in t)));w=(c2,tuple(sorted(co2[x] for x in t)));W.setdefault(u,[]).append((p,1,w));W.setdefault(w,[]).append((p,-1,u))
    done=set();M=[];n=len(o.P)
    for s in W:
        if s in done:continue
        x=s;last=None;r=np.zeros(n)
        while True:
            done.add(x);z=[z for z in W[x] if z[0]!=last or W[x][0][0]==W[x][1][0]][0];r[z[0]]+=z[1];last=z[0];x=z[2]
            if x==s:break
        M.append(r)
    M=np.array(M);e=np.linalg.eigvalsh(M.T@M);e=e[e>1e-8];return .5*np.log(e).sum(),len(e)
def f(s):
    g=np.random.default_rng(60000+s);N=12;L=N**.25;U=g.random((N,4))
    try:
        w=m.flat(U*L,np.full(4,L));o=m.sl.Net(U*L,np.full(4,L),w['cells']);c,k=carrier(o);a=m.weight(w,g.random(4));v=o.vol if hasattr(o,'vol') else abs(np.linalg.det(o.Q[:,1:]-o.Q[:,:1]))/24;return a,c,w['n'],k,float(np.log(v).sum()),float(o.s0.sum()),len(o.s0)
    except AssertionError:return None
if __name__=='__main__':
    with Pool(4) as p:R=np.array([x for x in p.map(f,range(96),chunksize=2) if x and np.isfinite(x[0])])
    n=R[:,2];res=lambda y,*Z:y-np.stack([np.ones(len(n)),n,*Z],1)@np.linalg.lstsq(np.stack([np.ones(len(n)),n,*Z],1),y,rcond=None)[0];a,c=res(R[:,0]),res(R[:,1]);O=dict(nets=len(n),ends_price=float(np.polyfit(n,R[:,0],1)[0]),carrier_price=float(np.polyfit(n,R[:,1],1)[0]),ends_scatter=float(a.std()),carrier_scatter=float(c.std()),go_together=float(np.corrcoef(a,c)[0,1]),ends_24=float(24*a.std()),ends_24_and_carriers_12=float((24*a+12*c).std()),best_number_of_carriers=float(-24*(a@c)/(c@c)),left_with_the_best=float((24*a-24*(a@c)/(c@c)*c).std()),ends_after_volumes_and_lengths=float(res(R[:,0],R[:,4],R[:,5]).std()));json.dump(O,open(f'{HERE}/what_freezes.json','w'),indent=1);print(json.dumps(O,indent=1))
