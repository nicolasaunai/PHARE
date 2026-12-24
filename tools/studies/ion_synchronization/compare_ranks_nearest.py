import sys,numpy as np,h5py
from scipy.spatial import cKDTree
exec(open('compare_ranks.py').read().split('names=')[0])
a,bs=sys.argv[1],sys.argv[2:]
with h5py.File(f'runs/{a}/ions_pop_protons_domain.h5') as f: ts=sorted(f['t'],key=float); L=[l for l in('pl0','pl1','pl2') if l in f['t'][ts[-1]]]
for t in ts:
    for l in L:
        A=get(a,t,l)[0]
        for b in bs:
            B=get(b,t,l)[0]; d,i=cKDTree(B).query(A); print(t[:5],l,b,len(A),len(B),'farthest match %.1e'%d.max(),'unmatched',int((d>1e-9).sum()),'one to one',len(np.unique(i))==len(A))
