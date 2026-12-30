"""When could it be known inside that there is no outside? And bounds on the size of the whole that hold for every kind of flat world.   python known.py"""
import json
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import quad
from reach import world,GLY
w=world();R=w['all'];F=.985*2*w['sky'];see=4/3*np.pi*w['past']**3
cover=4*(3*np.arccos(1/3)-np.pi)/3*(6**.5/4)**3*6*2**.5;pack=np.pi/18**.5               # Coxeter, Few and Rogers 1959 for covering space with balls (their simplex, worked out here: 1.432; the best one known has 1.4635); Hales for packing them
top,low=4/3*np.pi*R**3/cover/see,4/3*np.pi*(F/2)**3/pack/see
H0,Om=67.66,.3111;h=H0/100;Or=2.4728e-5/h**2*(1+.22710731766*3.046);OL=1-Om-Or;c=299792.458/H0/1000*GLY
E=lambda a:np.sqrt(Or/a**4+Om/a**3+OL);reach=lambda a:w['past']+quad(lambda x:c/(x*x*E(x)),1,a)[0];time=lambda a:quad(lambda x:c/(x*E(x)),1,a)[0]
r=dict(largest=top,smallest=low)
for nm,q in(('plain',.6455),('best of all kinds',.6383)):
    a=brentq(lambda a:reach(a)-q*F,1,50);r[nm]=dict(must_reach=q*F,years_from_now=time(a));print(nm,'word must have gone',round(q*F,1),'which is in',round(time(a),1),'billion years at the earliest')
r['sphere needs bend']=float((c*np.pi/R)**2);r['half sphere needs bend']=float((c*np.pi/2/R)**2)
print({k:v for k,v in r.items() if not isinstance(v,dict)});json.dump(r,open('known.json','w'),indent=1)
