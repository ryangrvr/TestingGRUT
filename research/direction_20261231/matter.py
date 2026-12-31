"""Can the swing make the matter that is left over? And what of the sign follows from the law alone?   ZERO_AND_ONE=<builder's folder> python matter.py"""
import os,sys,itertools as it,json,numpy as np;sys.path.insert(0,os.environ['ZERO_AND_ONE'])
from fractions import Fraction as F
from yardstick_burst import M,g,k6
from dark_weight import path
# A. everything of weight 4 that can be made from our parts without a yardstick. One family, all written left-handed: name, color (0,1,2 = 1,3,3bar), weak doublet?, hypercharge, quark number x3, lepton number
P=[('Q',1,1,F(1,6),1,0),('u',2,0,F(-2,3),-1,0),('d',2,0,F(1,3),-1,0),('L',0,1,F(-1,2),0,1),('e',0,0,F(1),0,-1),('n',0,0,F(0),0,-1)];Hs=[('H',1,F(1,2)),('H*',1,F(-1,2)),('',0,F(0))]
print('A. two parts of matter weigh 3 together, four weigh 6. So at weight 4 there are two, and one thing of weight 1: H, or a step');ok=[];bad=[]
for (p,q) in it.combinations_with_replacement(P,2):
    for h in Hs:
        if (p[1]+q[1])%3==0 and (p[2]+q[2]+h[1])%2==0 and p[3]+q[3]+h[2]==0:(ok if h[0] else bad).append((p[0]+q[0]+h[0],3+(h[0]!=''),p[4]+q[4],p[5]+q[5]))
print('   pairs with H (weight 4), with the change of quark number and of lepton number:',ok);print('   pairs without H (weight 3, they lack a thing of weight 1 that prefers no direction):',bad);print('   a step carries a direction and joins a part only with itself: changes nothing. -> without a yardstick no single meeting changes the number of quarks or of light parts:',all(o[2]==0==o[3] for o in ok))
# B. what has to be left over
eta=8.7e-11;need=79/28*eta;print('B. today %.1e quarks/3 per portion of heat. All whirls act on the halves with force only, so the halves without force must hold a net %.2e per portion of heat'%(eta,need))
cJ=3/8;n1=.0913;gam=45*3*n1**2*cJ**2*19.8/(24*np.pi);y=lambda T:2*gam/(2*np.pi**2/45*g*np.pi*np.sqrt(g/90)*3)*(T/M)**3
print('   ways to make them at all (both signs together). By the twist, each part of matter with each other (3/16 M^2) J^2 : rate %.2f T^8/M^4'%gam)
for T in(3.4e10,1.7e11,2.4e15):print('     heat %.1e GeV: %.0e per portion of heat, that is %.0e of what is needed, even if all had one sign'%(T,y(T),y(T)/need))
print('   by their tie to the Higgs relation: 11,000 times too few (MATTER.md). By the swing itself: none, for its tie to a part without weight can be turned away')
# C. the road over twisted light: L = (3/4) atan(b) x (sum of charges^2 = 10 for three families) alpha_Y/4pi Y Y~ ; strength of the twist xi = alpha_Y x 7.5 x (d atan b/dN) / 2 pi. Needed: about 4 or more (arXiv 1905.13318)
o,ne,b,H,s,C=path(90.,None);N=np.linspace(0,50,2001);th=np.arctan([b(n) for n in N]);rt=abs(np.gradient(th,N));xi=.015*7.5*rt/2/np.pi;i=np.argmax(xi)
print('C. twisted light: largest strength in the whole burst %.1e (%.0f steps before the end), at the end %.1e. Needed about 4: short by a factor %.0e, at the end %.0e'%(xi[i],N[i],xi[0],4/xi[i],4/xi[0]));print('   a tie so much stronger (x %.0e) would make the twist strongly coupled above M/(tie at that place) = %.0e GeV, where the burst itself has H = %.0e GeV'%(4/xi[0],M/np.sqrt(3/16)/(4/xi[0]),H(0)))
# D. if the Higgs relation came in copies as matter does: heavy copies fall apart unevenly (hep-ph/9907562)
T,m=3.4e10,3.4e13;Y=1.5*T/m;print('D. the swing makes up to %.0e heavy copies per portion of heat. Needed unevenness in how they fall apart: %.0e x (all / copies). With ties y it is about y^2/8 pi: y about %.2f if a tenth goes into copies'%(Y,need/Y,np.sqrt(8*np.pi*need/Y*10)))
