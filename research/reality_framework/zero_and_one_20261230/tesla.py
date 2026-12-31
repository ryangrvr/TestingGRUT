"""Ideas of Nikola Tesla that can be tested where GRUT is stuck.   python tesla.py"""
import io,contextlib
import numpy as np
with contextlib.redirect_stdout(io.StringIO()):
    import remember as m
G,M,c,R=6.6743e-11,1.98841e30,299792458.,6.957e8;a=4*G*M/c/c/R*206264.8;print('1. light at the edge of the sun: a force alone %.3f", bent space (our law) %.3f"'%(a/2,a))
t=np.linspace(0,2*np.pi,4001);f=lambda lag:np.cos(t)+1j*np.cos(t-lag);turn=lambda z:float(np.trapezoid((z.conj()*np.gradient(z,t)).imag,t)/2/np.pi)
print('2. two swings of equal strength, one behind the other by 0, 1/8, 1/4 of a turn, and ahead by 1/4: they turn round by',[round(turn(f(x)),3) for x in(0,np.pi/4,np.pi/2,-np.pi/2)])
w,v=np.linalg.eigh(m.P4);V=v[:,w>.5];q=lambda A:abs(V.conj().T@m.D(A)@V).max();print('   the relation that gives weight carries sign %.0e and matter %.0e: its turning leaves no matter over'%(q(m.H),q(m.B)))
hc=1.973e-7;Rw=1.6e12*9.461e15/2/np.pi;print('3. lowest tone of a closed world, once around 1600 thousand million light years: %.0e eV; electron 5e5 eV, that is tone number %.0e; tones there lie %.0e of its weight apart'%(1.5*hc/Rw,.511e6*Rw/hc,hc/Rw/.511e6))
