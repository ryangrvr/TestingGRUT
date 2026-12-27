"""For COME_AND_GO.md, section 3: which spaces have more ways to give and receive? Exact counts on 62 small spaces, and the same reading on large ones.    python which_spaces.py scratch      scratch: the folder with the runs of longer.py"""
import sys,os,math,numpy as np;HERE_=os.path.dirname(os.path.abspath(__file__));OLD_=os.path.abspath(sys.argv[1]);sys.path.insert(0,HERE_);sys.argv=['x','.','none']
import importlib.util as u
src=open(HERE_+'/surface.py').read().split("H=lambda")[0];exec(src.replace("HERE=os.path.dirname(os.path.abspath(__file__))","HERE='"+HERE_+"'"))
X=[];Y=[]
for m in(8,9):
    for seed in range(60):
        n,w,r=l.space(l.sphere(m,seed))
        if n not in(16,17,18,19,20):continue
        W=len(all_ways(n,w));p=sum(math.log(1+3.**-len(x)) for x in r);X.append(p);Y.append(math.log(W)-n*math.log(1.5))
        # a sheet of crumpled kind: small spaces with places of only four cells have more short rings
X=np.array(X);Y=np.array(Y);print(len(X),'spaces: extra ways beyond 1.5 for each cell, against what short rings should add: slope',round(np.polyfit(X,Y,1)[0],2),'correlation',round(np.corrcoef(X,Y)[0,1],3),'range of extra',round(Y.min(),2),round(Y.max(),2))
L=lambda f,i:l.space([list(map(int,open(f).readlines()[i].split()))[1+4*c:5+4*c] for c in range(int(open(f).readlines()[i].split()[0]))])
for name,sp in(('ordinary',l.space(l.sphere(640,9))),('crumpled',L(OLD_+'/none_4144.txt',-1)),('our space, 24 kinds',L(OLD_+'/both_24_4144_crumpled.txt',-1)),('stretched',L(OLD_+'/first_24_4144_stretched.txt',-1))):
    n,w,r=sp;q=np.bincount([len(x) for x in r],minlength=9);print(name,n,'cells; rings of 3, 4, 5, 6 for each cell',np.round(q[3:7]/n,3),'| extra from short rings, for each cell',round(sum(math.log(1+3.**-len(x)) for x in r)/n,4))
