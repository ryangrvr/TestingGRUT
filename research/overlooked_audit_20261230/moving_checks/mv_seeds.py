exec(open('mv_check.py').read().split("what=A[1]")[0])
import json;k=int(A[1]);bad=[];D=[]
for s in range(8000+k,8480,4):# exactly the nets of the frozen test A
    g=np.random.default_rng(s);N=12;L=N**.25;U=g.random((N,4));tw=g.random(4);b=L*np.exp(m.STRAIN*np.array([1.,-1,0,0])/2/2**.5)
    try:o=m.flat(U*L,np.full(4,L));p=m.flat(U*b,b);D.append(p["n"]-o["n"]);print("d",D[-1],flush=True)
    except AssertionError:bad.append(s);print("crash",s,flush=True);continue
    except Exception as e:bad.append((s,repr(e)[:60]))
print(json.dumps(dict(bad=bad,D=[int(x) for x in D])))
