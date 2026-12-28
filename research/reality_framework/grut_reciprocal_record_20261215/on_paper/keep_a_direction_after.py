"""Looked at after the score, for LASTING_FACT.md section 5: does the time in a sheet stop growing?    python keep_a_direction_after.py     under a minute; writes keep_a_direction_after.json"""
import sys,os,json;sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)));sys.argv=['x','n'];import keep_a_direction as k
J=[('direction',(n,n),1.,R,s) for n,R in((256,16),(128,40),(64,100),(24,300),(8,600)) for s in(51,52)]
if __name__=='__main__':
    with k.Pool(4) as p:A=p.map(k.life,J,chunksize=1)
    R={str(n*n):[a['rounds'] for a in A if a['places']==n*n] for n in(8,24,64,128,256)};json.dump(R,open(k.HERE+'/keep_a_direction_after.json','w'),indent=1);print(R)
