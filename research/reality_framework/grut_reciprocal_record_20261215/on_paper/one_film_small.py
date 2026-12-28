"""The rule "every place hears the same" in the exact world of six contacts. For ONE_FILM.md, section 6. Looked at, not frozen.    python one_film_small.py     under a minute; writes one_film_small.json"""
import os,sys,json;HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE);import phase as p;np=p.np;l=p.l
from scipy.sparse import diags,kron,eye
TS=(.5,1,2,4,8,16.)
def unlike(e):# how differently the six hear
    A=np.zeros((6,6))
    for a,b in e:A[a,b]=A[b,a]=1
    w,U=np.linalg.eigh(np.diag(A.sum(1))-A);K=(U*U)@np.exp(-np.outer(w,TS));return float(((K/K.mean(0)-1)**2).sum())
if __name__=='__main__':
    C=np.array([unlike(e) for e in l.ALL]);R={'double star':float(np.mean(C[l.DOUBLE])),'three pairs':float(C[l.APART][0]),'plain average of all patterns':float(C.mean()),'most alike, that is all alike, patterns':int((C<1e-9).sum())}
    for g in(0.,.2,1.,3.):
        H=p.H+g*kron(diags(C),eye(5),format='csr');go=lambda x,t:p.expm_multiply(-1j*t*H,x);R[f'weight {g}']={str(t):[round(p.p(go(p.plus,float(t))),4),round(p.p(go(p.minus,float(t))),4)] for t in(6,12,18,24)}
    json.dump(R,open(f'{HERE}/one_film_small.json','w'),indent=1);print(json.dumps(R,indent=1))
