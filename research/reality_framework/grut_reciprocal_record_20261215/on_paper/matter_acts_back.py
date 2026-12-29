"""The lightest cost of matter again, now with matter acting back on the field: the same draws as in the second asking of TOGETHER.md, each with the weight of all histories of matter. After the scores, and no test.   python matter_acts_back.py   writes matter_acts_back.json"""
import sys,os,json
sys.argv=['x','n'];HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE)
import coexist as c;np=c.np
from multiprocessing import Pool
def f(a):
    N,s=a;o=c.world('chance',(N**.25,)*4);g=np.random.default_rng(71000+s);e=o.ends(o.rule(o.field(c.TWO,g)),6.,True);return N,s,None if e is None else (float(e[0][0])/c.calm(dict(kind='chance',box=(N**.25,)*4,draw=s)),float(e[1]))
if __name__=='__main__':
    c.world('chance',(8**.25,)*4);c.world('chance',(32**.25,)*4)
    with Pool(4) as p:R=p.map(f,[(32,1000+s) for s in range(20)]+[(8,1000+s) for s in range(48)],chunksize=1)
    O={};old=json.load(open(f'{HERE}/coexist_again.json'))['matter']['quotient']
    for N in(8,32):
        q=np.array([x[2] for x in R if x[0]==N and x[2]]);w=np.exp(q[:,1]-q[:,1].max());a=np.arange(len(w));m=lambda i:(w[i]@q[i,0])/w[i].sum();J=[m(np.delete(a,i)) for i in a];O[N]=dict(without=float(q[:,0].mean()),as_scored=old[str(N)],with_it=float(m(a)),error=float(((len(a)-1)*np.var(J))**.5),draws=len(a),draws_that_count=float(w.sum()**2/(w@w)))
    for k in('without','with_it'):O['power '+k]=float(.25+np.log(O[8][k]/O[32][k])/np.log(4))
    O['error of the last']=float(np.hypot(O[8]['error']/O[8]['with_it'],O[32]['error']/O[32]['with_it'])/np.log(4));json.dump(O,open(f'{HERE}/matter_acts_back.json','w'),indent=1);print(json.dumps(O,indent=1))
