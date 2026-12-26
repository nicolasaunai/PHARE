"""massc.py run ... : change of the mass since the first dump, in % of the total: level 0 | composite (level 0 outside, level 1 inside) | hidden minus fine"""
import h5py,sys,numpy as np
from concurrent.futures import ProcessPoolExecutor
def cells(g,h,l):
    out={}
    for p in g.values():
        a=p[[k for k in p][0]][:].astype(float); nb=[int(v) for v in np.atleast_1d(p.attrs['nbrCells'])]; o=[round(float(v)/h) for v in np.atleast_1d(p.attrs['origin'])]
        a=a[tuple(slice((q-n-1)//2,(q-n-1)//2+n+1) for q,n in zip(a.shape,nb))]
        for ax in range(a.ndim): a=.5*(np.take(a,range(a.shape[ax]-1),ax)+np.take(a,range(1,a.shape[ax]),ax))
        if l:
            for ax in range(a.ndim): s=list(a.shape); s[ax]//=2; s.insert(ax+1,2); a=a.reshape(s).mean(ax+1)
            o=[v//2 for v in o]
        out[tuple(o)]=a
    return out
def mass(a):
    r,h=a; R=[]
    with h5py.File(f'runs/{r}/ions_pop_protons_density.h5') as f:
        ts=sorted(f['t'],key=float); ts=ts[::max(1,len(ts)//8)]
        for t in ts:
            c=cells(f['t'][t]['pl0'],h,0); N=np.max([np.add(o,v.shape) for o,v in c.items()],0); A=np.zeros(N); W=np.zeros(N,bool); F=np.zeros(N)
            for o,v in c.items(): A[tuple(slice(i,i+n) for i,n in zip(o,v.shape))]=v
            if 'pl1' in f['t'][t]:
                for o,v in cells(f['t'][t]['pl1'],h/2,1).items(): s=tuple(slice(i,i+n) for i,n in zip(o,v.shape)); F[s]=v; W[s]=1
            R.append((float(t),A.sum(),A[~W].sum()+F[W].sum(),A[W].sum()-F[W].sum()))
    return r,np.array(R)
if __name__=='__main__':
    J=[a.split(':') for a in sys.argv[1:]]
    with ProcessPoolExecutor(3) as p:
        for r,R in p.map(mass,[(a,float(b)) for a,b in J]): m=R[0,1]; print(f'{r:12s}',' '.join('%g:%+.2f|%+.2f|%+.2f'%(t,100*(a/m-1),100*(b/m-1),100*d/m) for t,a,b,d in R))
