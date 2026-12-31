"""Three questions to the law of YARDSTICK.md, answered exactly.   python law.py
Known split of the turning (arXiv 2108.05897): R = R0 + 2 div v - (2/3) v^2 + a^2/24,  X = -div a + (2/3) a.v ;  v = lengthwise part of the twist, a = its mirrored part"""
import sympy as sp, mpmath as mp
a,b,c,k,F,G,R,X,u,h,xi,ze,la=sp.symbols('a b c kappa F G R X u h xi zeta lambda',real=True);M=sp.symbols('M',positive=True);B=sp.symbols('beta',real=True)
print('A. what gives the dark thing its weight, if the law is written as  a R^2 + 2b RX + c X^2 + kappa R u^2   (u = twist against W)')
L=a*R**2+2*b*R*X+c*X**2+k*R*u**2;so=sp.solve([sp.diff(L,R)-F,sp.diff(L,X)-G],[R,X],dict=True)[0];V=sp.simplify((F*R+G*X-L).subs(so));Dl=a*c-b*b
yard={F:M**2/2,G:M**2*B/2};w=sp.simplify(sp.diff(-V.subs(yard),u,2).subs(u,0)/2);Ron=sp.simplify(so[R].subs(u,0).subs(yard));print('   its weight term is kappa x (turning that is there at the moment):',sp.simplify(w-k*Ron)==0,'| turning there =',sp.factor(Ron))
print('   at rest (beta = b/a):',sp.simplify(Ron.subs(B,b/a)),' = 4 x growth constant of empty space');print('   it changes its sign at beta = c/b, that is beyond rest by (ac-b^2)/(ab):',sp.simplify(c/b-b/a-Dl/(a*b))==0)
print('B. the same if W is nothing new, but the lengthwise part of the twist itself')
v,db,aa=sp.symbols('v dbeta a_',real=True);Q=(M**2/2)*(-sp.Rational(2,3)*v**2+aa**2/24)+(M**2/4)*(aa*db+sp.Rational(2,3)*B*aa*v);Q=sp.expand(Q.subs(aa,sp.solve(sp.diff(Q,aa),aa)[0]));v0=sp.solve(sp.diff(Q,v),v)[0];t=sp.symbols('t',real=True);Qs=sp.simplify(Q.subs(v,v0+t))
print('   v = v0 + w with v0 =',sp.factor(v0),'which is a pure slope, so it has no circle of its own');print('   what is left:',sp.factor(sp.expand(Qs).coeff(t,2)),'x w^2  and ',sp.factor(sp.expand(Qs).coeff(t,0)),'| mixed:',sp.simplify(sp.expand(Qs).coeff(t,1)))
print('   -> weight^2 = 6 g^2 M^2 (1 + beta^2) for W = v/3. Always positive, no kappa, and it grows with the swing beta')
print('C. the size of the Higgs relation in the same law, without a yardstick:  + (xi R + zeta X)|H|^2 - lambda |H|^4')
P=sp.symbols('P',nonnegative=True);L2=a*R**2+2*b*R*X+c*X**2+(xi*R+ze*X)*P-la*P**2;s2=sp.solve([sp.diff(L2,R)-F,sp.diff(L2,X)-G],[R,X],dict=True)[0];V2=sp.expand(sp.simplify((F*R+G*X-L2).subs(s2).subs(yard)))
e0=sp.simplify(V2.subs({B:b/a,ze:xi*b/a}));p=sp.Poly(sp.expand(e0),P);print('   hill for P = |H|^2 with zeta = (b/a) xi:',[sp.factor(q) for q in p.all_coeffs()],'(P^2, P, 1)');print('   the pull is the same for every beta:',sp.simplify(sp.diff(sp.diff(V2.subs(ze,xi*b/a),P).subs(P,0),B))==0)
e2=sp.symbols('eta',real=True);sq=sp.expand(a*(R+e2*P)**2+2*b*(R+e2*P)*X+c*X**2);print('   it is the same law with R -> R + eta |H|^2:',sp.simplify(sq-(a*R**2+2*b*R*X+c*X**2+2*a*e2*P*R+2*b*e2*P*X+a*e2**2*P**2))==0)
mp.mp.dps=260;Mp=mp.mpf('2.435e27');Lam=3*mp.mpf('1.4562e-33')**2*mp.mpf('0.6826');A=Mp**2/(16*Lam);lm=mp.mpf('0.129');vv=mp.mpf('246.22e9');eta=2*lm*vv**2/Mp**2;xx=2*A*eta;lb=lm-xx**2/(4*A)
f=lambda P_:(Mp**2/2-xx*P_)**2/(4*A)+lb*P_**2;Pm=-mp.diff(f,0)/mp.diff(f,0,2);print('   numbers: a = %s, eta = %s, xi = %s, written lambda = %s, measured lambda = %s'%tuple(mp.nstr(q,3) for q in(A,eta,xx,lb,mp.diff(f,0,2)/2)));print('   -> size of the Higgs relation from this law: %s GeV'%mp.nstr(mp.sqrt(2*Pm)/1e9,8))
print('D. the same law as two squares:  a (R + e X + eta |H|^2)^2 + c1 (X + s |H|^2)^2 - lambda |H|^4')
e,c1,s,eta=sp.symbols('e c1 s eta',real=True);L3=a*(R+e*X+eta*P)**2+c1*(X+s*P)**2-la*P**2;s3=sp.solve([sp.diff(L3,R)-F,sp.diff(L3,X)-G],[R,X],dict=True)[0];V3=sp.simplify((F*R+G*X-L3).subs(s3).subs(yard))
want=M**4/(16*a)+M**4/(16*c1)*(B-e)**2-eta*M**2/2*P+la*P**2+s*M**2/2*(e-B)*P;print('   hill = M^4/16a + (M^4/16 c1)(beta-e)^2 - (eta M^2/2)|H|^2 + lambda |H|^4 + (s M^2/2)(e-beta)|H|^2 :',sp.simplify(V3-want)==0)
cf=sp.Poly(sp.expand(L3),R,X,P);print('   it is the most general law of this kind: 6 numbers for the 6 pieces R^2, RX, X^2, R|H|^2, X|H|^2, |H|^4:',[sp.factor(cf.coeff_monomial(q)) for q in(R**2,R*X,X**2,R*P,X*P,P**2)])
