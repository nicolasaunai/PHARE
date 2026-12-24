import h5py, numpy as np
def ions(run,t,l):
    f=h5py.File(f'runs/{run}/ions_pop_protons_domain.h5'); g=f['t'][f'{t:.10f}'][f'pl{l}']; h=.5/2**l
    q=[(p['iCell'][:,0],p['delta'][:,0],p['v'][:],p['weight'][:,0]) for p in g.values()]
    c,d,v,w=[np.concatenate(z) for z in zip(*q)]; return (c+d)*h-150,v,w,c
