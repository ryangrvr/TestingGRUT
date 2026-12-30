"""Net number of species (each counted with the sign of its hands) in the model's own rough field:
half the change of the index between flux +1 and flux -1 through two planes. One species = +1."""
from lib import *
import json
kind=sys.argv[1];box=eval(sys.argv[2]);seed=int(sys.argv[3]);al=float(sys.argv[4]);R=eval(sys.argv[5]);d0=int(sys.argv[6]);T=float(sys.argv[7]);t=time.time()
o=world(kind,box,seed);B=[relax(o,flux(o,0,1,1)+flux(o,2,3,s))[0] for s in(1,-1)];g=np.random.default_rng(500+d0);out={r:[] for r in R};n=0
while time.time()-t<T:
    th=o.field(al,g);n+=1
    for r in R:out[r].append((index(o,th+B[0],r)-index(o,th+B[1],r))/2)
print(kind,[round(float(x),2) for x in box],'net',seed,'strength',al,'draws',n,'| net species at depth',{r:f'{np.mean(v):+.2f}±{np.std(v)/max(len(v)-1,1)**.5:.2f}' for r,v in out.items()},flush=True)
json.dump({str(r):v for r,v in out.items()},open(f'rough_{kind}_{seed}_{d0}_{al}.json','w'))
