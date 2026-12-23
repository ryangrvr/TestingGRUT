"""Two-dimensional cells, solved exactly. Space is a ring of L links. A link can split in L ways and two neighbours can merge in L ways. A stage with L open links has weight L^-p.
p = 1 is the fair lot: every open link equally likely to be next. How do duration and space grow for this and other lots?"""
import numpy as np
from fractions import Fraction
def world(N,p,low=3):# forward and backward sums over all histories of N stages from the smallest ring to the smallest ring
    top=N//2+low+2;L=np.arange(top+1,dtype=float);w=np.zeros(top+1);w[low:]=L[low:]**(1-p);f=np.zeros(top+1);f[low]=1.;F=[f]
    for _ in range(N):g=np.zeros(top+1);x=f*w;g[low+1:]+=x[low:-1];g[low:-1]+=x[low+1:];g/=g.sum();F.append(g);f=g
    b=np.zeros(top+1);b[low]=1.;space=turns=0.;S=np.zeros(N+1)
    for i in range(N,-1,-1):
        q=F[i]*b;q/=q.sum();S[i]=(q*L).sum();turns+=(q[low:]/L[low:]).sum()
        if i:g=np.zeros(top+1);g[low:-1]+=b[low+1:];g[low+1:]+=b[low:-1];b=g*w;b/=b.sum()
    return S.mean(),turns# mean size of space, and duration counted in turns: a stage with L open links is 1/L of a round
if __name__=='__main__':
    import json,os;R={}
    for p in(.8,.9,.95,1.,1.05,1.1,1.2):
        r=[(N,)+world(N,p) for N in(500,1000,2000,4000)];x=np.log([a[0] for a in r]);g=[float(np.polyfit(x,np.log([a[i] for a in r]),1)[0]) for i in(1,2)];R[str(p)]=dict(cells=[a[0] for a in r],space=[round(float(a[1]),2) for a in r],rounds=[round(float(a[2]),2) for a in r],growth_of_space=round(g[0],3),growth_of_duration=round(g[1],3));print('p',p,'space',[round(a[1],1) for a in r],'rounds',[round(a[2],1) for a in r],'growth of space',round(np.polyfit(x,np.log([a[1] for a in r]),1)[0],2),'of duration',round(np.polyfit(x,np.log([a[2] for a in r]),1)[0],2))
    # the step that forces the fair lot: two regions with x and y open walls, one closing cell each. Together f(x+y)(f(x)+f(y)), apart f(x)f(y)
    f=lambda n:Fraction(1,n);print('fair lot keeps regions independent:',all(f(x+y)*(f(x)+f(y))==f(x)*f(y) for x in range(1,40) for y in range(1,40)))
    json.dump(R,open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'lot.json'),'w'),indent=1)
