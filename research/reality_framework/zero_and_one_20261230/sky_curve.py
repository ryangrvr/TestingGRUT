"""The curve of GRUT for the oldest light, for the figure.   python sky_curve.py <folder with the data> [3.044: slant put in ; 3.106: GRUT 1]  (writes curve.json there)"""
import json,sys,numpy as np,camb
S=sys.argv[1];NEW=len(sys.argv)>2;NN=sys.argv[2] if NEW else '3.185';q=json.load(open('sky_%s.json'%NN))['oldest light and galaxies']['q'];ob,oc,H0,tau,lA,ns,cal=q
p=camb.set_params(ombh2=ob,omch2=oc,H0=H0,tau=tau,As=np.exp(lA)*1e-10,ns=ns,nnu=float(NN),mnu=.06,num_massive_neutrinos=1,lmax=2700,lens_potential_accuracy=1);cl=camb.get_results(p).get_cmb_power_spectra(spectra=['total'],CMB_unit='muK')['total'][:,0]/cal**2
l,X,s=np.loadtxt(S+'/cl_cmb_plik_v22.dat').T;l,X,s=l[:215],X[:215],s[:215];f=l*(l+1)/2/np.pi
json.dump(dict(l=l.tolist(),y=(X*f).tolist(),e=(s*f).tolist(),cl=cl[2:2520].tolist()),open(S+'/curve.json','w'));print(l[0],l[-1],(X*f).max(),cl[2:2520].max())
