"""How much turn does a group of contacts have, and how much can it hold? For SIZE_AND_TURN.md. Exact, or counted on our spaces. Nothing is fitted.    python size_and_turn.py     a minute; writes size_and_turn.json"""
import sys,os,json,math
import numpy as np
from scipy.optimize import brentq
HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE);sys.argv=['s','n'];import steps as s
pi=math.pi;R={}
# 1. what each contact must hold and can hold, model by model (the reviewer's list, by my own route)
f1=lambda x:1/(1-x)**2-1;f2=lambda x:(1+x)/(1-x)**3-1;rate=lambda F:-math.log(brentq(F,1e-9,.9))/pi
R['share of what is needed']={'one two-way state for each smallest contact':math.log(2)/pi,'all sizes, in any order':rate(lambda x:f1(x)-1),'and simple triangulations':rate(lambda x:(256/27)**.5*f1(x)-1),'and all triangulations':rate(lambda x:(12*3**.5)**.5*f1(x)-1),'and both ends counted':rate(lambda x:(12*3**.5)**.5*f2(x)-1)}
x=math.exp(-pi);R['what one contact of a cut weighs, where 1 would cost nothing']=dict(all_sizes=f1(x),smallest_only=2*x);R['size of the smallest contact, in Planck areas']={'if size is turn':4*pi,'if it holds one bit and a horizon is full':4*math.log(2),'if a cut costs nothing, all sizes allowed':8*pi*.5*rate(lambda x:f1(x)-1)}
# 2. grouping. A turn of the group as a whole acts on the sum of the contacts, with their directions. r = size of that sum over the sum of the sizes
h=lambda r:-(1+r)/2*math.log((1+r)/2)-(1-r)/2*math.log((1-r)/2);R['the group holds just what it must at r']=brentq(lambda r:h(r)-pi*r,1e-6,.9)
def solid(n,rng):# a flat space without order, cut into cells; a flat cut through it that follows the walls
    L=n**(1/3);V,Z=s.closed_box(rng.random((n,3))*L*0+(P:=rng.random((n,3))*L),np.full(3,L),3.2);Q=P[V]+Z*L;g=np.linalg.inv(Q[:,1:]-Q[:,:1]).transpose(0,2,1);vol=np.abs(np.linalg.det(Q[:,1:]-Q[:,:1]))/6;g=np.concatenate([-g.sum(1,keepdims=True),g],1);A=-3*vol[:,None,None]*g;return L,V,Z,Q,A,vol
def wall_cut(L,V,Z,Q,A,axis,at):# cells whose middle lies between 'at' and half a box further. The walls out of them near the first face make the cut
    m=Q.mean(1)[:,axis];inn=((m-at)%L)<L/2;F={};out=[]
    for i in range(4):
        k=[a for a in range(4) if a!=i]
        for c in range(len(V)):
            r=sorted((int(V[c,a]),*map(int,Z[c,a])) for a in k);b=np.array(r[0][1:]);key=tuple((q[0],*(np.array(q[1:])-b)) for q in r)
            if key in F:
                d,j=F.pop(key)
                if inn[c]!=inn[d]:a,b_=(c,i) if inn[c] else (d,j);out.append((a,A[a,b_]))
            else:F[key]=(c,i)
    near=[(c,a) for c,a in out if ((Q[c].mean(0)[axis]-at)%L)<L/4];return near
rng=np.random.default_rng(1);rough=[];stage=[];pairs=[]
for n in(200,500,1200):
    for t in range(2):
        W=solid(n,rng);L=W[0]
        for ax in range(3):N=wall_cut(*W[:5],ax,rng.random()*L);a=np.array([v for _,v in N]);S=np.linalg.norm(a.sum(0));rough.append(S/np.linalg.norm(a,axis=1).sum());c=[x for x,_ in N];_,k=np.unique(c,return_counts=True);stage.append((len(N),S,int((k==1).sum()),int((k==2).sum()),int((k==3).sum())))
R['cuts along the walls of a flat space without order']=dict(r=[float(np.min(rough)),float(np.mean(rough)),float(np.max(rough))],share_held_if_turned_that_much=float(h(np.mean(rough))/(pi*np.mean(rough))),looks_smaller_by=float(1/np.mean(rough)))
# 3. the same cuts if nothing holds the contacts in line: every cell in any of its balanced states, all alike likely. Exact for each cell: two walls of one cell are turned to nothing or to one, half and half
two=.5*math.log(2)+.5*math.log(6);three=2*math.log(2);T=[]# entropies of two and of three of the four walls of a balanced cell (three walls hold as much as the fourth and the cell's own two states)
for n,S,a,b,c in stage:J2=.75*(a+2*b+3*c)-.5*(b+3*c);e=a*math.log(2)+b*two+c*three;j=(-1+math.sqrt(1+4*J2))/2;T.append((n,round(j/(n/2),4),round(e/(2*pi*j),3)))
R['if nothing keeps contacts in line: contacts, r, what it holds over what it must']=sorted(T)
json.dump(R,open(f'{HERE}/size_and_turn.json','w'),indent=1);print(json.dumps(R,indent=1))
