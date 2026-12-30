"""Which matter makes the four 'where we stop' sums vanish? Exact fractions, standard one-loop values.
Rows: vacuum energy (Lambda^4), gravity (Lambda^2), and the two curvature-squared sums c (x120) and a (x360), which are logarithmic."""
from fractions import Fraction as F
#             vac  grav      c   a
FIELD=dict(end=(-2,F(1,6),3,F(11,2)),force=(2,F(-4,6),12,62),scalar=(1,F(0),1,1),four=(2,F(2,6),-8,-28))   # scalar: conformally coupled
def total(**n):return [sum(F(k)*FIELD[f][i] for f,k in n.items()) for i in range(4)]
show=lambda x:'  '.join(f'{n}={v}' for n,v in zip(('vacuum','gravity','c','a'),x))
if __name__=='__main__':
    print('48 ends, 12 forces, Higgs (4 scalars)   ',show(total(end=48,force=12,scalar=4)),'  <- the -68, 0 and +292 of WHICH_CUT section 9')
    print('48 ends, 12 forces                      ',show(total(end=48,force=12)))
    print('48 ends, 12 forces, 36 four-derivative  ',show(total(end=48,force=12,four=36)))
    print('the same with a Higgs                   ',show(total(end=48,force=12,four=36,scalar=4)))
    three=[];logs=[];all4=[]
    for w in range(0,401):
        # c=0 and a=0 give d=30+w/8 and s=96-2w for 12 forces
        d=30+F(w,8);s=96-2*w
        if s<0 or d.denominator>1:continue
        t=total(end=w,force=12,four=d,scalar=s);assert t[2]==t[3]==0;logs.append((w,int(d),s))
        if t[0]==0:three.append((w,int(d),s))
        if t[0]==0 and t[1]==0:all4.append((w,int(d),s))
    print('12 forces, c=a=0 (ends, four-derivative, ordinary scalars):',logs)
    print('12 forces, c=a=vacuum=0:',three,'| all four rows:',all4)
