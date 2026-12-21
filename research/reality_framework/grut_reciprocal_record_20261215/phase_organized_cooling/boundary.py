"""Localize numerical crossings. Keep the sparse occupation sweep separate."""
from doublet import *
if __name__=='__main__':
    w=Path(sys.argv[1]).resolve();results=[]
    for n in [128,256,311,312,313]:
        results.append(one((n,2,n+1)))
    # The endpoint with the largest deviation in the dyadic data is used to bracket
    # a crossing. Check the remaining three settings on either side as well.
    for n in [87200,87300,87400,87500]:
        for L in [1,2]:results.append(one((n,L,176)))
    dump(w/'boundary.json',results)
