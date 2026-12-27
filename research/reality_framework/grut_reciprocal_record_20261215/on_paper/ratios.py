"""Which ratios of tilt to turn can a contact have if both come in whole steps? For SIZE_AND_TURN.md, section 5.    python ratios.py     a second; writes ratios.json"""
import os,json,math
from fractions import Fraction as F
HERE=os.path.dirname(os.path.abspath(__file__));H=[F(n,2) for n in range(0,41)]
def ratios(j):# a turn in four like directions is a left one and a right one. Either they add up to the turn in space and their difference is the tilt, or the other way round
    return {(a-b)/(a+b) for a in H for b in H if a>=b and a+b==j}|{(a+b)/(a-b) for a in H for b in H if a>b and a-b==j}
need=-math.log(1-2**-.5)/math.pi;R=dict(needed=need,smallest_contact=[str(x) for x in sorted(ratios(F(1,2)))[:4]],one_ratio_for_the_four_smallest_kinds=[str(x) for x in sorted(set.intersection(*[ratios(F(n,2)) for n in(1,2,3,4)]))[:4]],any_below_one=bool([x for x in ratios(F(1,2)) if x<1]));json.dump(R,open(f'{HERE}/ratios.json','w'),indent=1);print(json.dumps(R,indent=1))
