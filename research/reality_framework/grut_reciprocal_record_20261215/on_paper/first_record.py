"""How much of the time is it nothing again? For NOTHING.md, section 5. A row of states: nothing, something, held once, held twice, and so on. Each can go over into the next and back.    python first_record.py     at once"""
import numpy as np
for n in(2,3,4,6,10,30,100):w,v=np.linalg.eigh(np.eye(n,k=1)+np.eye(n,k=-1));print(n,'states: nothing for',round(float((v[0]**4).sum())*100,2),'percent of the time; exact',round(150/(n+1),2))
