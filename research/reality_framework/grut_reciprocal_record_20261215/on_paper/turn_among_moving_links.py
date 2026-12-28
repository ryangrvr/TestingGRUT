"""Does the conditional turn of the first record survive when the links move? The test is the reviewer's (issue 36). For WHAT_A_LINK_IS.md, section 3. The world of letting_go.py and phase.py, with nothing changed.
python turn_among_moving_links.py run      once, about a minute; writes turn_among_moving_links.json and prints the verdict
python turn_among_moving_links.py after    longer times and restless links, looked at after"""
import sys,os,json,math;ARG=list(sys.argv);HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE);sys.argv=['x','n'];import letting_go as l,numpy as np
from collections import Counter
from scipy.sparse import block_diag,kron,eye
from scipy.sparse.linalg import expm_multiply
from multiprocessing import Pool
T=math.pi/2**.5;P=l.PAIRS;I=l.ONE# the pairs: leaves of one middle place, the middle two, leaves of the other
star=l.AT[tuple(sorted(l.STAR))];deg=Counter(z for p in l.STAR for z in p);m1,m2=[z for z in deg if deg[z]==3];leaves=lambda m:[z for p in l.STAR if m in p for z in p if z not in(m1,m2)]
A,C=leaves(m1),leaves(m2);a=.75*I+l.SS[tuple(A)];c=.75*I+l.SS[tuple(C)];sw=lambda i,j:2*l.SS[i,j]+.5*I# read from the relationships and from nothing else
J2=1.5*I+2*(l.SS[A[0],A[1]]+l.SS[A[0],m1]+l.SS[A[1],m1])+.75*I;w,v=np.linalg.eigh(J2);four=v[:,abs(w-.75)<1e-8];Q=four@four.T;X=(sw(A[0],m1)-sw(A[1],m1))/3**.5
def H(h):
    o=[]
    for e in l.ALL:d=Counter(z for p in e for z in p);o.append(.75*len(e)*I+sum((l.SS[p] for p in e if d[p[0]]+d[p[1]]>2),np.zeros((5,5))))
    return block_diag(o,format='csr')-h*kron(l.MOVE,eye(5),format='csr')
def look(j):
    h,times=j;M=H(h);y=np.zeros((5*len(l.ALL),5),complex);y[5*star:5*star+5]=np.eye(5);out=[];t0=0.;D=np.repeat(l.DOUBLE,5)
    for t in times:
        y=expm_multiply(-1j*(t-t0)*M,y);t0=t;U=y[5*star:5*star+5];same=float((abs(U@Q)**2).sum()/4);G=(U.conj().T@X@U@X);G=(G+X@U.conj().T@X@U)/2;r={}
        for nm,K in(('settled',I-c),('unsettled',c)):
            s=[u for u in np.linalg.svd(Q@K@Q)[0].T[:2]];r[nm]=float(np.mean([(u.conj()@G@u).real for u in s])/np.mean([np.linalg.norm(U@u)*np.linalg.norm(U@X@u) for u in s]))
        out.append(dict(time_over_T=t/T,same_star=same,any_double_star=float((abs(y[D]@Q)**2).sum()/4),comparison=r,lost_to_the_fifth=float((abs((I-Q)@U@Q)**2).sum()/4)))
    return h,out
if __name__=='__main__' and ARG[1]=='run':
    assert four.shape[1]==4 and np.abs(a@a-a).max()<1e-9;_,o=look((.05,[T/2,T]));z=o[1];q=z['comparison'];V='it survives' if z['same_star']>=.8 and q['unsettled']<=-.9 and q['settled']>=.9 and z['lost_to_the_fifth']<=.05 else 'it does not' if z['same_star']<.5 or q['unsettled']>-.5 else 'not decided'
    json.dump(dict(verdict=V,patterns=len(l.ALL),links_restless=.05,at=o),open(f'{HERE}/turn_among_moving_links.json','w'),indent=1);print(V,len(l.ALL));[print(x) for x in o]
if __name__=='__main__' and ARG[1]=='after':
    with Pool(4) as p:R=p.map(look,[(h,[T*k for k in(1,2,3,5,9,15)]) for h in(0.,.05,.1,.2)])
    json.dump(R,open(f'{HERE}/turn_among_moving_links_after.json','w'),indent=1)
    for h,o in R:print('restless',h,*['\n   T times %d: same star %.2f, any double star %.2f, settled %.2f, unsettled %.2f, fifth %.3f'%(round(x['time_over_T']),x['same_star'],x['any_double_star'],x['comparison']['settled'],x['comparison']['unsettled'],x['lost_to_the_fifth']) for x in o])
