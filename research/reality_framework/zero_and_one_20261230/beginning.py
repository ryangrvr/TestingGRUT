"""How the size of the world runs through zero, for contents that thin out as size^-n.   python beginning.py
u is the distance that light has covered. Einstein: (da/du)^2 = a^(4-n), so a = (|n-2| u/2)^(2/(n-2)).
Asked: is zero reached after a finite u, and is the other side then the opposite, a(-u) = -a(u), smoothly?"""
import json
from fractions import Fraction as F
import numpy as np
from scipy.integrate import quad
rows=[]
for name,n in(('steady growth (a burst)',F(0)),('a slower burst',F(1)),('bent space',F(2)),('12/5',F(12,5)),('8/3',F(8,3)),('matter',F(3)),('light',F(4)),('a rolling field',F(6))):
    far=[quad(lambda s:np.exp(s*(float(n)/2-1)),np.log(e),0)[0] for e in(1e-6,1e-12,1e-24)]        # u from size e to size 1
    finite=abs(far[2]-far[1])<1e-2*far[2] and far[2]<1e3;p=None if n<=2 else 2/(n-2);smooth=p is not None and p.denominator==1
    other=('never gets to zero' if not finite else 'the opposite' if smooth and p%2==1 else 'the same again' if smooth else 'no smooth way through')
    if p is not None:                                                         # check the power law against the equation itself
        u=.7;a=lambda u:(float(n-2)*u/2)**float(p);d=(a(u+1e-5)-a(u-1e-5))/2e-5;assert abs(d*d/a(u)**float(4-n)-1)<1e-7
    rows.append(dict(contents=name,n=str(n),light_covers=[round(x,3) for x in far],zero_is_reached=bool(finite),power=str(p),other_side=other));print(rows[-1])
json.dump(rows,open('beginning.json','w'),indent=1)
