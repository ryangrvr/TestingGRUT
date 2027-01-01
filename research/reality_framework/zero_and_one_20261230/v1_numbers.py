"""Numbers of the book GRUT, Version 1, that no other program prints: the shape of space and the distances, all with 3.106 kinds of neutrinos.   python v1_numbers.py
Needs sky_3.106.json (sky_test.py) and bend_3.106_*.json (bend.py)."""
import json,numpy as np
from scipy.integrate import quad
q0=json.load(open('sky_3.106.json'))['oldest light and galaxies'];q=q0['q'];t0=q0['total']
p=[(0.,t0)]+[(b,json.load(open('bend_3.106_%+.4f.json'%b))['total']) for b in(-.0025,.0025,.005)];x,y=np.array(sorted(p)).T
A,B,C=np.polyfit(x[1:],y[1:],2);m=-B/2/A;s=1/np.sqrt(A);print('bend of space, free: %.4f +- %.4f ; flat is worse by %.2f = %.1f sigma (a ball is below zero)'%(m,s,t0-(C-B*B/4/A),np.sqrt(t0-(C-B*B/4/A))))
w=json.load(open('weaken_3.106.json'));print('growth of empty space free: better by %.2f with two more numbers'%w['better'])
H0=q[2];Om=(q[0]+q[1]+.06/93.14)/(H0/100)**2;Og=2.4728e-5/(H0/100)**2;Or=Og*(1+3.106*7/8*(4/11)**(4/3));OL=1-Om-Or;dh=977.79/H0;f=lambda a:1/np.sqrt(Or+Om*a+OL*a**4)
a,b=quad(f,0,1)[0]*dh,quad(f,1,np.inf)[0]*dh;print('light: %.1f so far and %.1f more, together %.1f thousand million light years ; once around the ball if its bend is 0.0031: %.0f'%(a,b,a+b,2*np.pi*dh/np.sqrt(.0031)))
print('shares today: ordinary %.3f dark %.3f space %.3f'%(q[0]/(H0/100)**2,q[1]/(H0/100)**2,OL))
