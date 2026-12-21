from conversion_inputs import *
def run(j):
    p,w,i,k,g=j
    call([w/'timing',chart(p,i)/'core',w/f'first{i}_{k}_{g}.txt',k,settings(p,i)['raw'],w/f'tab8192_12_{k}',g])
if __name__=='__main__':
    p,w=args();build(w,'timing')
    pool(run,[(p,w,i,k,g) for k,g in [(64,1),(128,1),(128,0)] for i in [169,162]],4)
