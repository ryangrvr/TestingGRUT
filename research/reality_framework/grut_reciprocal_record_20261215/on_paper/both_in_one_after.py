"""Looked at after the score, for BOTH_IN_ONE.md section 5: other strengths of the law, and early and late moments.    python both_in_one_after.py     about a minute"""
import sys,json;sys.argv=['x','n'];import both_in_one as b;np=b.np;import math
def go(j):
    m,name,lam=j;w=b.World(m,3,(1,) if name=='one half' else tuple(range(m+1)),lam*b.SHELL(m)/4);y=w.push();Y=[y]
    for _ in range(120):Y.append(b.expm_multiply(-1j*.2*w.H,Y[-1]))
    R=w.reader(2);c=math.cos(b.cap(w.N));f=lambda g,near:float(np.trapezoid(np.where(b.S_>c if near else b.S_<-c,g,0),b.S_));out=[]
    two=np.array([sorted(w.o.L[i][0] for i in b.bits(q&~w.base))==[m+1,m+2] for q in w.S]);B=(b.blind(m+1,m+2),b.blind(m+1,m+1))
    for lo,hi in((1,10),(10,20),(20,60),(60,120)):
        Z=Y[lo:hi];C=np.sum([[np.vdot(z,r@z).real for r in R] for z in Z],0);p=b.curve(C,b.S_)/C[0];a=sum((abs(z[two&(w.pairs==2)])**2).sum() for z in Z)/C[0];n0=a*B[0]+(1-a)*B[1];out.append((round(float(C[0]/len(Z)),3),round(f(p,1)/f(n0,1),2),round(f(p,1)/f(p,0),2)))
    return w.N,name,lam,out
if __name__=='__main__':
    from multiprocessing import Pool
    J=[(3,'any number',l) for l in(.25,.5,1.,2.)]+[(3,'one half',l) for l in(.25,.5,1.,2.)]
    with Pool(4) as p:A=p.map(go,J,chunksize=1)
    print('times 0.2-2, 2-4, 4-12, 12-24: (second raised, near over blind, near over opposite)')
    for a in A:print(*a)
    json.dump(A,open(b.HERE+'/both_in_one_after.json','w'),indent=1)
