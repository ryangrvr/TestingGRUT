exec(open('mv_check.py').read().split("what=A[1]")[0])
for s in(8014,8025,8042):
    g=np.random.default_rng(s);N=12;L=N**.25;U=g.random((N,4));tw=g.random(4);b=L*np.exp(m.STRAIN*np.array([1.,-1,0,0])/2/2**.5)
    for nm,B in(('even',np.full(4,L)),('stretched',b)):
        r=[]
        for reach in(2.2,2.8,3.5,4.4,5.5):
            V,Z=m.sl.st.closed_box(U*B,B,reach*(np.prod(B)/N)**.25);Q=(U*B)[V]+Z*B;d=abs(np.linalg.det(Q[:,1:]-Q[:,:1]))/24;r.append((reach,len(V),round(d.sum()/np.prod(B)-1,6)))
        print(s,nm,'reach, cells, filled too much or too little:',r,flush=True)
