"""Why would zero split? Exact checks for WHY_ZERO_SPLITS.md.    python why_split.py     seconds; writes why_split.json"""
import os,json,math
import numpy as np
from scipy.integrate import quad
HERE=os.path.dirname(os.path.abspath(__file__));R={}
def turns(j):# the three turns of a thing of size j
    n=int(round(2*j+1));m=j-np.arange(n);p=np.diag(np.sqrt(j*(j+1)-m[1:]*(m[1:]+1)),1);return [(p+p.T)/2,(p-p.T)/2j,np.diag(m)]
# 1. what one reads on a contact of size j, along any direction
rng=np.random.default_rng(1);R['readings along any direction']={str(j):sorted({round(float(x),6)+0. for u in rng.normal(size=(20,3)) for x in np.linalg.eigvalsh(sum(a*b for a,b in zip(u/np.linalg.norm(u),turns(j))))}) for j in(.5,1,1.5)}
# 2. two halves that together are zero, with no direction preferred: how undecided is each?
for j in(.5,1,1.5):
    a=turns(j);n=len(a[0]);I=np.eye(n);T=sum((np.kron(x,I)+np.kron(I,x))@(np.kron(x,I)+np.kron(I,x)) for x in a);w,v=np.linalg.eigh(T);k=v[:,0].reshape(n,n);p=np.linalg.eigvalsh(k@k.conj().T);R.setdefault('two halves of zero',{})[str(j)]=dict(ways=int((w<1e-9).sum()),bits_hidden_in_a_half=float(-(p*np.log2(p)).sum()),the_most_there_can_be=math.log2(n),bits_hidden_in_the_whole=0.)
# 3. how many ways are there to add up to zero? all contacts of the smallest size, in a row
def ways(n):
    c={0:1}
    for _ in range(n):
        d={}
        for s,x in c.items():
            d[s+1]=d.get(s+1,0)+x
            if s:d[s-1]=d.get(s-1,0)+x
        c=d
    return c.get(0,0)
W=[ways(2*k) for k in range(9)];R['ways to be zero with 0, 2, 4 ... contacts']=W;R['share of the whole zero, if all ways up to that many count alike']=[round(1/sum(W[:k+1]),5) for k in range(9)]
# 4. the same with the rule that a cut costs nothing: what can stand on a contact, with its weight, adds up to one
mu=lambda p:2/math.pi*math.sin(p)**2;x=1-2**-.5
small=quad(lambda p:mu(p)/(1-math.cos(p)),0,math.pi)[0];allsizes=quad(lambda p:mu(p)/(2-1/(1-2*x*math.cos(p)+x*x)),0,math.pi)[0];un=quad(lambda p:mu(p)*math.exp(math.cos(p)),0,math.pi)[0];una=quad(lambda p:mu(p)*math.exp(1/(1-2*x*math.cos(p)+x*x)-1),0,math.pi)[0]
s=0;t=1.;m=0;partial={}
for k in range(1,10**6+1):
    t*=(2*k-1)/(2*(k+1));s+=t;m+=2*k*t
    if k in(10,1000,10**6):partial[str(2*k)]=m/(1+s)
R['chance that zero stays whole, if a cut costs nothing']=dict(smallest_contacts_in_a_row=1/small,all_sizes_in_a_row=1/allsizes,smallest_without_names=1/un,all_sizes_without_names=1/una);R['mean number of contacts, counted up to 20, 2000, 2 million']=partial
json.dump(R,open(f'{HERE}/why_split.json','w'),indent=1);print(json.dumps(R,indent=1))
