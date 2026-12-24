import h5py,numpy as np,sys
def get(r,t,l):
    with h5py.File(f'runs/{r}/ions_pop_protons_domain.h5') as f:
        g=f['t'][t][l]; own={}
        q=[]
        for k,p in g.items():
            q.append(np.c_[p['iCell'][:].reshape(len(p['v']),-1),p['delta'][:].reshape(len(p['v']),-1),p['v'][:],p['weight'][:].reshape(-1,1)]); own[k]=(p.attrs['origin'][0],int(p.attrs['nbrCells'][0]))
    a=np.concatenate(q); return a[np.lexsort(a.T[::-1])],own
names=sys.argv[1:]
with h5py.File(f'runs/{names[0]}/ions_pop_protons_domain.h5') as f: ts=sorted(f['t'],key=float); L=[l for l in('pl0','pl1','pl2') if l in f['t'][ts[-1]] and len(f['t'][ts[-1]][l])]
w=0
for t in ts:
    for l in L:
        A,o=get(names[0],t,l)
        for n in names[1:]:
            B,ob=get(n,t,l)
            if A.shape!=B.shape: print('  DIFFERENT COUNT',t[:5],l,n,len(A),len(B)); continue
            w=max(w,np.abs(A-B).max())
owners={l:sorted({k[:2] for k in get(names[-1],ts[-1],l)[1]}) for l in L}
print(names[0][:-2],'dumps',len(ts),'levels',L,'ions at the end',[len(get(names[0],ts[-1],l)[0]) for l in L],'largest difference %.1e'%w,owners)
