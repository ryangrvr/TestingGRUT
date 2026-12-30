"""The rewritten law and its carrier, checked with symbols. python law_check.py"""
import sympy as sp
z,u,p,x=sp.symbols('z u phi x',positive=True)
Y=(z/(z+2))**2;dz=z**2*(1-Y);U=z/(z+2)
print('u prime = 2(y-y^2):',sp.simplify(sp.diff(U,z)*dz-2*(U**2-U**4))==0)
yp=sp.simplify(2*U*sp.diff(U,z)*dz);print('y prime = 2(y-y^2)?',sp.simplify(yp-2*(U**2-U**4))==0,'| y prime = 4 y^(3/2) (1-y)?',sp.simplify(yp-4*U**3*(1-U**2))==0)
# the carrier: a plain field with phi' = 2u has the same expansion. Its potential in closed form
us=(1+sp.exp(-2*p))**sp.Rational(-1,2);print('u(phi) solves du/dphi = u(1-u^2):',sp.simplify(sp.diff(us,p)-us*(1-us**2))==0)
V=lambda q:(1-q)/(1+q)*(1-2*q**2/3);s=sp.symbols('s',positive=True);print('V on the plateau, s=e^phi:',sp.series(V(s/sp.sqrt(1+s**2)),s,0,4))
f=sp.symbols('f',real=True);w=(1+sp.exp(-2*f))**sp.Rational(-1,2);T=(1-w)/(1+w);e=2*w**2
print('the field obeys its own equation of motion, what is left over at f = -3, 0, 2:',[sp.N((4*w**2*(1-w**2)+(3-e)*2*w+3*sp.diff(T*(1-2*w**2/3),f)/T).subs(f,v),30) for v in(-3,0,2)])
# if the share itself followed lam (y - y^2): end of the burst at y = 1/2, 55 steps earlier
import math
for lam in(2.,.2,.125,.05,.03):y=1/(1+math.exp(lam*55));print('share changes by %.3f (y - y^2): color %.3f ripples %.4f'%(lam,1-4*y-lam*(1-y),32*y))
