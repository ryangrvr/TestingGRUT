"""Do gravity and the forces ask for the same highest pitch? For TONES_NOT_CELLS.md, section 8. One-loop running, measured forces, nothing fitted.    python highest_pitch.py     writes highest_pitch.json"""
import os,json,math
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__));MZ,MP=91.1876,1.220890e19;sin2,alpha,strong=.23122,1/127.951,.1180;a1,a2,a3=.6*(1-sin2)/alpha,sin2/alpha,1/strong;b1,b2,b3=41/10,-19/6,-7.
R=dict(gravity_asks_for_GeV=MP*math.sqrt(math.pi/8))
# only the known particles: where do two of the three forces meet?
meet=lambda x,y,p,q:MZ*math.exp(2*math.pi*(x-y)/(p-q));R['known particles only: pairs of forces meet at GeV']=dict(first_and_second=meet(a1,a2,b1,b2),second_and_third=meet(a2,a3,b2,b3),first_and_third=meet(a1,a3,b1,b3))
# Corrected on 28 December: the height of the sum is not free. The forces fix it. One over their strength is (2/pi) times the height f0, and one over G is (8/pi) f0 times the square of the highest pitch, if the sum ends sharply or like exp(-u). So the pitch is half the Planck mass times the root of the strength
def asks(u,forces):p=MP/2/math.sqrt(u);return dict(gravity_asks_for_GeV=p,over_what_the_forces_ask_for=p/forces)
R['corrected, for the largest published value, 6.3e16 with 1/strength 36.2']=asks(36.2,6.3e16)
# forces of Pati and Salam above a middle pitch. Three families of 16, and other fields (left doublets, right doublets, fours) that count s
def solve(sL,sR,s4):# s: how many complex doublets of each hand, and complex fours, in the fields that are not matter
    bL,bR,b4=-22/3+4+sL/6,-22/3+4+sR/6,-44/3+4+s4/6# unknown: the middle pitch, the highest, and the common strength there
    A=np.array([[b2,bL,1.],[b3,b4,1.],[b1-.4*b3,.6*bR,.6]]);c=np.array([a2,a3,a1-.4*a3]);x,y,u=np.linalg.solve(A,c);m=MZ*math.exp(2*math.pi*x);return dict(middle_GeV=m,highest_GeV=m*math.exp(2*math.pi*y),gravity_over_this=MP*math.sqrt(math.pi/8)/(m*math.exp(2*math.pi*y)),one_over_strength=u,corrected=asks(u,m*math.exp(2*math.pi*y)))
R['forces of Pati and Salam']={'fewest other fields: (2,2,1) and (2,1,4)':solve(2,2+4,2),'and (1,1,15)':solve(2,6,2+8),'the same for both hands: (2,2,1), (2,1,4), (1,2,4)':solve(6,6,4)}
json.dump(R,open(f'{HERE}/highest_pitch.json','w'),indent=1);print(json.dumps(R,indent=1))
