"""Does a smooth field foretell every step of the recorded walks along the sheets? Nothing is fitted. For TOGETHER.md, section 2.   python along_the_sheet.py"""
import sys,os,json
sys.argv=['x','n'];HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE)
import balance as b;np=b.np
from scipy.sparse.linalg import splu
from multiprocessing import Pool
R=[x for x in json.load(open(f'{HERE}/balance_runs.json')) if x['what']=='flux']
def f(x):# the least that a field without steps pays for the sheet drawn to its m-th wall, against how many histories were found
    o=b.make(x['kind'],x['places'],x['seed']);j,k,r=b.sheet(o,*x['plane'],where=x['where']);A=(o.d.T@o.d).tocsc();y=np.zeros(len(o.F));E=[0.];M=list(range(1,len(j)+1,max(1,len(j)//30)))
    if len(j) not in M:M.append(len(j))
    out=[]
    for m in M:
        y[:]=0;y[j[:m]]=2*k[:m];z,i=b.cg(A,o.d.T@y,rtol=1e-8,maxiter=4000);q=y-o.d@z;out.append((m,x['way'][m],-(q@q)/2/b.SEEN[x['kind']],x['way_error'][m]))
    return x['kind'],x['places'],out
if __name__=='__main__':
    with Pool(4) as p:
        for k,n,o in p.imap(f,R):o=np.array(o);u,v=o[:,1],o[:,2];s=(u@v)/(v@v);print(k,n,'found over foretold along the way: slope %.3f'%s,'worst miss %.2f of %.1f'%(abs(u-v).max(),abs(u).max()),'first wall: found %.3f foretold %.3f'%(np.exp(u[0]),np.exp(v[0])),'miss in the middle',np.round((u-v)[[2,len(u)//4,len(u)//2,3*len(u)//4,-1]],2),flush=True)
