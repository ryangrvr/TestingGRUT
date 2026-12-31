"""What must the missing piece of GRUT 1.0 do, so that matter is left over?   python missing.py"""
import itertools as it,json,numpy as np,sympy as sp
from fractions import Fraction as Fr
from scipy.optimize import brentq
# parts of one family, all written left-handed: color (1,3,-3), weak doublet, hypercharge ; the first two are the half that moves, the rest the half that stays
P=dict(Q=(3,2,Fr(1,6)),L=(1,2,Fr(-1,2)),u=(-3,1,Fr(-2,3)),d=(-3,1,Fr(1,3)),e=(1,1,Fr(1)),n=(1,1,Fr(0)));moves='QL'
def free(c):                                                          # all counts (one number for each part and each relation) that every meeting keeps, hypercharge left out
    names=sorted({x for m in c for x,_ in m});A=sp.Matrix([[dict_sum(m,x) for x in names] for m in c]);return names,A.nullspace()
def dict_sum(m,x):return sum(s for y,s in m if y==x)
H=[[('Q',1),('u',1),('H',1)],[('Q',1),('d',1),('H',-1)],[('L',1),('e',1),('H',-1)],[('L',1),('n',1),('H',1)]]
whirl=[[('Q',9),('L',3)]]                                             # a whirl: from each family three quarks and one light part
def count(c,extra=()):
    n,N=free(c);return len(N)
print('A. what always stays the same (numbers of kept counts, hypercharge is always one of them)');base=H+whirl
print('   law of 1.0 with whirls: %d -> hypercharge and quark/3 minus light parts'%count(base));print('   the same if the halves without force had no tie to the Higgs relation: %d -> their own number is kept too'%count([c for c in base if ('n',1) not in c]+[[('n',0),('H',0)]]))
print('   So the surplus can only come through that tie, and it is 3e-13: 11,000 times too few such halves are ever made (MATTER.md). It does not matter what the swing does.')
print('B. every new relation (without spin) that can meet a half without force and another part. Kept: B-L. Is the number of the halves without force changed? Would protons fall apart? Does it tie the two halves, as ours does?');rows=[]
def meets(S):                                                         # all meetings of two parts with S or its opposite
    c,w,y=S;o=[]
    for a,b in it.combinations_with_replacement(P,2):
        for s in(1,-1):
            ca,cb,cs=P[a][0],P[b][0],c*s if abs(c)==3 else 1;col=sorted([ca,cb,cs]);okc=col in([1,1,1],[-3,1,3],[3,3,3],[-3,-3,-3]);okw=(P[a][1]*P[b][1]*w) in(1,4)
            if okc and okw and P[a][2]+P[b][2]+s*y==0:o.append((a,b,s))
    return o
for p in P:
    c0,w0,y0=P[p];S=(-c0 if abs(c0)==3 else 1,w0,-y0-P['n'][2]);m=meets(S);C=base+[[(a,1),(b,1),('S',s)] for a,b,s in m];nm,N=free(C);sym=len(N)
    drop=[c for c in C if c!=H[3]];_,N2=free(drop);iq=0;nn,_2=free(drop);idx=nn.index('n');nu=len(N2)>2                                # with our own tie to n left out: is a separate count of n still kept?
    q=lambda x:{'Q':1,'u':-1,'d':-1}.get(x,0);l=lambda x:{'L':1,'e':-1,'n':-1}.get(x,0);bs={(-s*(q(a)+q(b)),-s*(l(a)+l(b))) for a,b,s in m};pr=len({x[0] for x in bs})>1
    rows.append((p,S,m));print('   with %s: color %2d, weak %d, charge y %5s | meets %-34s | B-L kept %-5s | number of n changed %-5s | protons fall apart %-5s | ties the halves %s'%(p,S[0],S[1],S[2],' '.join(a+b for a,b,_ in m),sym>=2,not nu,pr,all((a in moves)!=(b in moves) for a,b,_ in m)))
print('   -> the ones that change it, keep B-L, spare protons and tie the two halves of matter: only the one with L, that is a second relation like the Higgs relation (and its colored brother with Q)')
# C. how many, and which tie may a heavy one have? h = the light one. A loop of the common tie mixes them and gives neutrinos weight: y_n(h) ~ n_c y(h) y_n(1) y_f(1)/16pi^2, must stay below 3e-13
need=2.45e-10;Ym=.75*4e10/3.4e13;print('C. needed: %.2e per portion of heat. The swing makes at most %.0e pairs, if all of it went there. One heavy relation alone gives nothing, for a preference needs two ways that differ in phase'%(need,Ym))
yh=dict(top=(.45,3),bottom=(.0065,3),tau=(.0100,1),charm=(1.5e-3,3),muon=(5.9e-4,1),electron=(2.8e-6,1),up=(3e-6,3));T={}
for f,(y,n) in yh.items():
    p=min(3e-13*16*np.pi**2/(n*y),1.);got=Ym*np.sqrt(n)*p/8/np.pi;T[f]=got/need;print('   heavy ones tied to the same pair as the %-8s: largest surplus without a chance cancellation %.0e = %.0e of what is needed'%(f,got,got/need))
print('   (and with the share that the law gives to a pair of heavy ones, about 1 in 35, even the electron and the up kind miss it by a factor of %.0f and %.0f)'%(35/T['electron'],35/T['up']))
# the same by counting: heavy one joins L_i with e_j and L_k with n_l. Each family keeps its own count, which fixes that of n_l: i + k - j. Our light relation can give n_l weight only if that is the count of a single family
for Nf in(1,2,3):
    ok=[(i,j,k) for i in range(Nf) for j in range(Nf) for k in range(Nf) if i!=j and k!=j];print('   %d famil%s: ways to tie a heavy one so that neutrinos stay light by themselves: %d of %d'%(Nf,'y' if Nf==1 else 'ies',len(ok),Nf**3))
print('   such ties need only be about %.3f strong (two heavy ones alike, 1 part in 35 of the swing)'%np.sqrt(8*np.pi*need/(Ym/35)))
# D. which weight, and what becomes of the kinds of neutrinos?
g=106.75;Mp=2.435e18
for y in(.02,.1,.5):M=(y**4*9/(16*np.pi)/(3.42*8*np.pi)*(4e10)**3*Mp)**.25;print('D. ties %.2f: the halves without force stay out of the heat if the heavy ones weigh more than %.0e GeV; the swing can make them up to 1.7e13'%(y,max(M,4e10*(1 if y>.05 else 1))))
N=lambda k,c,p:3.044+2.86*(1+c*p/2)/((6*k-1)**2+c*(1-p/2));out={}
print('E. kinds of neutrinos, if c heavy relations are light enough to be made (below 1.7e13 GeV), and a share p of them falls into halves without force')
for c,p in((0,0),(2,.1),(2,.5),(3,.5),(6,.5),(9,.5)):
    lo=brentq(lambda k:N(k,c,p)-3.13,.5,9);out['%d %.1f'%(c,p)]=(lo,N(1.5,c,p));print('   c %d, p %.1f: k above %.2f (the Higgs relation holds up to 1.5) -> %s'%(c,p,lo,'%.2f to 3.13'%N(1.5,c,p) if lo<1.5 else 'closed'))
json.dump(dict(cancel=T,kinds=out),open('missing.json','w'),indent=1)
print('F. the old count, matter against carriers (48 - 4 x 12 = 0 for three families), with the twist as a thirteenth: families needed = 4 x 13 / 16 = %.2f'%(4*13/16))
