"""How finely may a relation compare? After the score of section 6 of WHAT_IS_PASSED_ON.md, and no test. python counted_far.py   writes counted_far.json"""
import sys,os,json,subprocess
sys.argv=['x','n'];HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE)
import counted as c;np=c.np
from multiprocessing import Pool
def job(M,N=300,seed=4242):
    g=np.random.default_rng(seed);box=np.full(4,N**.25);X=g.random((N,4))*box;V,Z=c.sl.st.closed_box(X,box,2.6);o=c.Walls(V,Z,g.permutation(N));w=c.waves(o,X[V]+Z*box,box,c.SMALL+c.TWICE);e=c.even(o,w).reshape(8,6).mean(1);e0=(4*e[:4].mean()-e[4:].mean())/3
    f=f'{c.TMP}/far{M}.bin';n=o.n*(M%2)
    with open(f,'wb') as h:np.array([len(o.E),len(o.F),24,3000,8,800,seed+M],np.int64).tofile(h);o.e.astype(np.int32).tofile(h);o.s.astype(np.int32).tofile(h);n.astype(np.int32).tofile(h);w[:24].astype(float).tofile(h)
    p=subprocess.run([os.environ['FAR'],f,f+'.n',str(M)],capture_output=True,text=True,check=True);m=np.fromfile(f+'.n',np.int32);os.remove(f);os.remove(f+'.n');assert abs(m).max()<=M;r=np.array([[float(x) for x in l.split()] for l in p.stdout.splitlines()]).mean(1)
    a=c.strength(r.mean()*e0/e[:4].mean());return M+1,float(a),float(a*r.std()/7**.5/r.mean()),float(p.stderr)
if __name__=='__main__':
    R=[]
    with Pool(int(os.environ.get('CORES',2))) as p:
        for x in p.imap(job,[1,2,3,5,7,11]):R.append(x);print('answers a wall can give %d: strength %.4f +- %.4f, times (answers^2-1)/3: %.3f, moves %.2f'%(*x[:3],x[1]*(x[0]**2-1)/3,x[3]),flush=True)
    json.dump([dict(answers=x[0],strength=x[1],error=x[2]) for x in R],open(f'{HERE}/counted_far.json','w'),indent=1)
