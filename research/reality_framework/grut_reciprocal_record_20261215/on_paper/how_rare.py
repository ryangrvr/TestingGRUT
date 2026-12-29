"""How rare must matter be for the far force to live? After the scores of HOW_MANY_ANSWERS.md, and no test. One net by chance with 250 places, from an empty and from a full start.  python how_rare.py"""
import sys,os
sys.argv=['x','n'];sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import balance as b;np=b.np
from multiprocessing import Pool
def f(a):
    z,rich=a;o=b.make('chance',250,60606);w=b.both(o,b.c.SMALL);coin=(w**2).sum(1).reshape(4,2,6).mean((0,2));n=None
    if rich:_,_,n=b.run(o,w[:1],1,1.,300,1,1,5)
    r,acc,m=b.run(o,w,1,z,1200,4,300,int(1000*z)+rich,n=n);q=r[:,:-1].reshape(4,4,2,6).mean((0,1,3));return z,rich,r[:,-1],1-(q[1]/coin[1])/(q[0]/coin[0]),q
if __name__=='__main__':
    with Pool(4) as p:
        for z,rich,oc,g,q in p.imap(f,[(z,k) for z in(.34,.36,.38,.40,.42,.45) for k in(0,1)]):print('step counts %.2f'%z,'start full ' if rich else 'start empty','occupied',np.round(oc,3),'gap %.3f'%g,flush=True)
