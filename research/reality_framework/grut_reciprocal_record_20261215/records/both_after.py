"""Read after the score of BOTH_HOLD.md: is space round, or does it begin to stretch? In a round space of three dimensions the number of cells at distance x of the longest way goes as sin(pi x)^2.
Then the spread of distances is 0.362 of their mean. Stretched space has more, crumpled space less. python both_after.py scratch      half a minute"""
import sys,os,json,subprocess
import numpy as np
OUT=os.path.abspath(sys.argv[1]);HERE=os.path.dirname(os.path.abspath(__file__));sys.argv=['both.py',OUT,'none'];import both as b
def shape(t):
    z=b.read(t);P=np.concatenate([np.ones((len(z),1)),z[:,6:]],1);P/=P.sum(1)[:,None];r=np.arange(P.shape[1]);m=(P*r).sum(1);s=np.sqrt((P*r**2).sum(1)-m**2);p=P.mean(0);x=np.linspace(0,1,2001);f=np.sin(np.pi*x)**2;F=np.cumsum(f)/f.sum()# best round space for this mean
    L=2*m.mean();G=np.interp((r+.5)/L,x,F,right=1);return float((s/m).mean()),float(np.abs(np.cumsum(p)-G).max())
if __name__=='__main__':
    print('exact, round:',round(float(np.sqrt(np.pi**2/12-.5)/(np.pi/2)),4));R={}
    for n in b.N:
        for name,t in[('ordinary space',''.join(b.sphere(b.V[n],9000+i) for i in range(16))),('nothing held',open(f'{OUT}/none_{n}.txt').read())]+[(f'{K} of each, from {k}',open(f'{OUT}/both_{K}_{n}_{k}.txt').read()) for K in b.KINDS for k in b.BEGIN]+[('stretched, as it began',''.join(open(f'{OUT}/first_{K}_{n}_stretched.txt').read() for K in b.KINDS))]:
            a,c=shape(t);R[f'{n} cells | {name}']=dict(spread_over_mean=a,farthest_from_round=c);print(f'{n} | {name:32s} spread / mean {a:.3f}   largest difference from a round space {c:.3f}')
    json.dump(R,open(f'{HERE}/both_after.json','w'),indent=1)
