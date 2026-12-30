"""All logs deleted: how well does today tell yesterday, and how well does it tell tomorrow? Exact, for the copying law of GRUT on a small ring (records/RECORDS.md):
a place that holds a thing can write it into a blank neighbour, and can clear it from a neighbour that holds the same. Every step can be undone. Two kinds of thing. python yesterday.py"""
import itertools as it,numpy as np
from scipy.linalg import expm
n=6;S=list(it.product(range(3),repeat=n));ix={s:i for i,s in enumerate(S)};R=np.zeros((len(S),)*2)
for s in S:
    for a in range(n):
        for b in((a+1)%n,(a-1)%n):
            if s[a]:
                if s[b]==0:t=list(s);t[b]=s[a]
                elif s[b]==s[a]:t=list(s);t[b]=0
                else:continue
                R[ix[tuple(t)],ix[s]]+=1
R-=np.diag(R.sum(0));assert abs(R-R.T).max()==0# undoing is as likely as doing
H=lambda p:float(-(p[p>1e-300]*np.log2(p[p>1e-300])).sum())
def look(p0,T,d):# bits that are missing about the day before and the day after, if all of today is seen
    P=lambda t:expm(R*t);past=P(T-d)@p0;now=P(T)@p0;J=P(d)*past[None];F=P(d)*now[None];return H(J.ravel())-H(now),H(F.ravel())-H(now)
one=np.zeros(len(S));
for c in(1,2):s=[0]*n;s[0]=c;one[ix[tuple(s)]]=.5
settled=expm(R*200)@one
print('a day is one try for each contact and direction. Bits missing about ... if all of today is seen')
for nm,p,T in(('a young world, today is day 2',one,2.),('day 3',one,3.),('day 6',one,6.),('a settled world',settled,3.)):y,m=look(p,T,1.);print(f'  {nm:32s} yesterday {y:.3f} | tomorrow {m:.3f} | yesterday is known better by {m-y:+.3f}')
