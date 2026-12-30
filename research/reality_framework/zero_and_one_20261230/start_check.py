"""The reviewer's objection to my "excluded": does the color with self-feeding light depend on when the waves are prepared?   python start_check.py smooth|keeps <edge over heat>"""
import sys
import numpy as np
import bath as b
keeps=int(sys.argv[1]=='keeps');cold=float(sys.argv[2]);P=[b.answer('takes part',1/45.7,cold,1e-18,1.,3.8,keeps,ki=k) for k in(20.,40.,80.)]
print(sys.argv[1],'edge over heat',cold,': start twice as early -> strength times',[round(P[i+1]/P[i]) for i in(0,1)],'; color if all waves are prepared at one moment: about %.1f'%(1+np.log(P[2]/P[1])/np.log(2)))
