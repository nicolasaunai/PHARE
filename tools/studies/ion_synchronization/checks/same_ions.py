"""same_ions.py run0 run1 t : same ions on each level, whatever their order?"""
import h5py,sys,numpy as np
a,b,t=sys.argv[1:4]
def L(r,l):
    with h5py.File(f'runs/{r}/ions_pop_protons_domain.h5') as f:
        k=min(f['t'],key=lambda k:abs(float(k)-float(t))); q=[np.c_[p['iCell'][:].reshape(len(p['v']),-1),p['delta'][:].reshape(len(p['v']),-1),p['v'][:],p['weight'][:].reshape(-1,1)] for p in f['t'][k][l].values()]
    q=np.concatenate(q); return q[np.lexsort(q.T[::-1])]
for l in('pl0','pl1'):
    A,B=L(a,l),L(b,l); print(t,l,len(A),len(B),'largest difference' ,np.abs(A-B).max() if A.shape==B.shape else 'counts differ', 'rows that differ',int((A!=B).any(1).sum()) if A.shape==B.shape else '')
