"""Looked at after the score, for ONE_FILM.md section 5: the same worlds grown on to 256 places.    python one_film_after.py     some minutes; writes one_film_after.json"""
import sys,os,json;sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)));sys.argv=['x','n'];import one_film as o
o.SIZES=(64,128,256)
if __name__=='__main__':
    with o.Pool(4) as p:A=p.map(o.film,[('music',k,s,256,'everywhere') for k in('solid','sheet') for s in(9901,9902)],chunksize=1)
    R=[dict(kind=a['kind'],sizes=[[x['places'],round(x['hops'],2),round(x['real'],2),round(x['network'],2),round((x['hops']-x['network'])/(x['real']-x['network']),2),round(x['written'],2),x['keeps'],x['real_keeps']] for x in a['sizes']],seconds=round(a['seconds'])) for a in A];json.dump(R,open(o.HERE+'/one_film_after.json','w'),indent=1)
    for r in R:print(r)
