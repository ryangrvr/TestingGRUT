"""The exact test of MINUS.md.
python minus.py scratch paper     the size of space alone, one second
python minus.py scratch score     the frozen list, once, a few minutes; writes minus.json"""
import sys,os,json,subprocess
from collections import defaultdict
from fractions import Fraction as Fr
from multiprocessing import Pool
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__));OUT,MODE=os.path.abspath(sys.argv[1]),sys.argv[2];sys.argv=['combined.py',OUT];sys.path.insert(0,f'{HERE}/../records');import combined as c
P=2**61-1;num=lambda x:Fr(x).numerator*pow(Fr(x).denominator,-1,P)%P
def paper():# (motion of size) = M, for a space of S cells, solved upward from one cell
    R={}
    for M in(3,30,100):
        L=60*M;p=np.zeros(L+2);p[1]=1e-250
        for s in range(1,L+1):p[s+1]=2*((s-M)*p[s]-.5*np.sqrt(s*(s-1.))*p[s-1])/np.sqrt(s*(s+1.))
        for lo in(10*M,30*M):
            q=p[lo:2*lo];n=(np.sign(q[1:])!=np.sign(q[:-1])).sum();f=lambda s:2*np.sqrt(2*M*s)/np.pi;R[f'held energy {M}, sign changes from {lo} to {2*lo} cells']=[int(n),round(float(f(2*lo)-f(lo)),1)]
    return R
def load(N):
    st={};E=defaultdict(list)
    for l in subprocess.run([f'{OUT}/loose',str(N)],capture_output=True,text=True,check=True).stdout.splitlines():
        x=l.split()
        if x[0]=='n':st[int(x[1])]=tuple(map(int,x[2:]))
        else:E[int(x[1])].append((int(x[2]),int(x[3]),tuple(map(int,x[4:]))))
    c.DATA[N,1]=(st,E)
c.DATA={}
def solve(j):
    N,size,turn,tie=j;y=c.solve((N,1,'site','back',{1:size,4:size,2:turn,3:turn,5:tie,6:tie}));return dict(begins=bool(y[0]),left=y[1],of=y[2])
Q=(271828182845904523,314159265358979323,141421356237309504)
SIGNS={'all count above zero (as before)':(1,1,1),'size below zero':(-1,1,1),'size and reconnecting below zero':(-1,-1,1),'reconnecting below zero':(1,-1,1)}
LAWS={f'{n} | {w}':tuple(a*b%P for a,b in zip(s,q)) for n,s in SIGNS.items() for w,q in(('all steps alike',(1,1,1)),('without pattern',Q))}
SCAN={f'a change of size counts -{r}, reconnecting {"-" if t<0 else "+"}{abs(t)}':(num(-Fr(r)),num(t),1) for r in('1/4','1/3','1/2','2/3','3/2','2','3','4','5','6','8','10','12') for t in(1,-1)}
if __name__=='__main__':
    if MODE=='paper':print(json.dumps(paper(),indent=1))
    if MODE=='score':
        for o,d in(('loose','../records'),('exact','bench')):subprocess.run(['g++','-O3','-march=native','-std=c++17','-w','-o',f'{OUT}/{o}',f'{HERE}/{d}/{o}.cpp'],check=True)
        load(7);load(8)
        with Pool(4) as p:
            A=dict(zip(SCAN,p.map(solve,[(7,*v) for v in SCAN.values()],chunksize=1)));usual=5;more={n:SCAN[n] for n,o in A.items() if o['left']>usual}
            J=[(8,*v) for v in(*LAWS.values(),*more.values())];B=dict(zip([*LAWS,*more],p.map(solve,J,chunksize=1)))
        R=dict(paper=paper(),smaller_scan=A,larger=B,verdict='room for something to happen' if any(o['begins'] and o['left']>1 for n,o in B.items() if 'as before' not in n) else 'still one state');json.dump(R,open(f'{HERE}/minus.json','w'),indent=1);print(json.dumps(dict(larger=B,verdict=R['verdict'],scan=sorted({o['left'] for o in A.values()})),indent=1))
