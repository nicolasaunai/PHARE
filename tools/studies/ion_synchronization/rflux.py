"""reconnected flux two ways along each sheet: half the integral of |By| (counts every small island), and max-min of the flux function (the main X and O points only)"""
import ran,sys,numpy as np
def two(r,t):
    h=ran.shape(r)[2]; b=np.nan_to_num(ran.field(r,'EM_B',t,0,'y'))[:-1]; o=[]
    for y in(6.4,19.2):
        q=b[:,int(round(y/h))]; q=q-q.mean(); p=np.cumsum(q)*h; o+=[.5*abs(q).sum()*h,np.ptp(p)]
    return o
if __name__=='__main__':
    for r in sys.argv[2:]: print(f'{r:11s}','  '.join(f'{t}: '+' '.join(f'{v:.2f}' for v in two(r,float(t))) for t in sys.argv[1].split(',')))
