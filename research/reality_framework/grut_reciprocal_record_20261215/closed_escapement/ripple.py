"""After the score. The matched chamber again, with spins that never leave their ground state."""
from setup import *
w=Path(sys.argv[1]).resolve();s=json.loads((here/'scores.json').read_text())['three_leg'];rows={}
for i in FRESH:
    a=simulate(core(w,i),rules(w,8192),parts(w,8192,True),END);f=a['first'][a['legs']==3]
    rows[i]=dict(times=TIMES,without_ripple=[int(((f>=0)&(f<=t)).sum()) for t in TIMES],with_ripple=s[str(i)]['matched']['missed']);print(i,rows[i])
dump(here/'ripple.json',rows)
