"""One rule for all forces and for gravity.   python common.py"""
import json
import numpy as np
out={};l=np.arange(0,6000.);sc=lambda s,m=0:((2*l+3)*(l+1)*(l+2)/6*np.exp(-s*(l*(l+3)+m))).sum()
ca=lambda s:((l*(l+3)*(2*l+3)/2*np.exp(-s*(l+1)*(l+2)))[1:]).sum()-sc(s);ma=lambda s:-(8*(l+3)*(l+2)*(l+1)/6*np.exp(-s*(l+2)**2)).sum()/2
def w(h):s=np.array([.002,.003,.004,.006]);p=np.polyfit(s,[h(x)*6*x*x for x in s],3)[::-1];return p[1]/2
print('1. weights: carrier without mass %+.2f, with its own mass %+.2f; Higgs number %+.2f, if it notices the curvature with 1/6: %+.2f, with 1/3: %+.2f; matter %+.2f'%(w(ca),w(lambda s:ca(s)+sc(s)),w(sc),w(lambda s:sc(s,2)),w(lambda s:sc(s,4)),w(ma)))
out['weights']=[w(ca),w(lambda s:ca(s)+sc(s)),w(sc),w(lambda s:sc(s,2)),w(lambda s:sc(s,4)),w(ma)]
# ---- 2. if the Higgs relation gets its law from matter as well: links M in  (Dirac + M)^2 = -D^2 + R/4 + M^2 + gamma.dM ;  fourth heat coefficient tr(E^2/2 + R E/6), E = -(R/4 + M^2 + gamma.dM)
import sympy as sy
R,M,d=sy.symbols('R M d');E2=(R/4+M**2)**2+d**2;a4=sy.expand(E2/2-R/6*(R/4+M**2));k=a4.coeff(d,2);c=a4.coeff(R,1).coeff(M,2);print('2. Higgs law made by matter: %s (dM)^2 + %s R M^2 -> as (1/2)[(dM)^2 + x R M^2] this is x = %s'%(k,c,c/k));out['xi']=str(c/k)
# ---- 3. least number of families for the right sign, rule by rule ----------------------------------------------------------------------------------------------
def least(f):
    for F in range(1,40):
        if f(F)>1e-9:return F
g=lambda F,x,V:16*F+4*(1-6*x)-4*V;c3=lambda F,V:4*F/3-11*V;c2=lambda F,V:4*F/3+1/6-22/3*V;c1=lambda F,V:4*F/3+1/10
print('3. least number of families so that each has the right sign, if its strength comes from the parts alone:');print('   %-46s gravity  strong  weak  electric(y)  all'%'rule')
for nm,x,V in(('only matter counts',1/6,0),('matter and Higgs (free)',0,0),('all count, Higgs free',0,1),('all count, Higgs law from matter',1/6,1)):
    r=[least(lambda F:g(F,x,12*V)),least(lambda F:c3(F,V)),least(lambda F:c2(F,V)),least(lambda F:c1(F,V))];print('   %-46s %7d %7d %5d %12d %4d'%(nm,*r,max(r)));out[nm]=r+[max(r)]
# ---- 4. the rule 'only matter counts' says: one strength for all three at the finest step ----------------------------------------------------------------------
MZ=91.19;al=1/127.95;s2=.2312;a3=.118;inv=np.array([.6*(1-s2)/al,s2/al,1/a3]);b=np.array([41/10,-19/6,-7]);MP=1.22e19
for F in(1,3):L=MP*np.sqrt(12*np.pi/(16*F));bb=np.array([4*F/3+.1,4*F/3+1/6-22/3,4*F/3-11]) ;print('4. finest step from gravity, %d famil%s: %.2f Planck lengths'%(F,'y' if F==1 else 'ies',MP/L))
L=MP*np.sqrt(12*np.pi/48);x=inv-b/2/np.pi*np.log(L/MZ);print('   1/strength there, from what is measured: electric(y) %.1f, weak %.1f, strong %.1f -> should all be the same'%tuple(x));out['there']=x.tolist()
t=(inv[0]-inv[1])*2*np.pi/(b[0]-b[1]);com=inv[0]-b[0]*t/2/np.pi;print('   if electric(y) and weak agree, the strong one would be %.3f here, measured 0.118'%(1/(com+b[2]*t/2/np.pi)));out['strong']=float(1/(com+b[2]*t/2/np.pi))
print('5. weight of empty space + 2 x strength of gravity = 12 - 6 x carriers:',all(4+2*V-32*F+2*(16*F+4-4*V)==12-6*V for V in range(20) for F in range(9)));json.dump(out,open('common.json','w'),indent=1)
