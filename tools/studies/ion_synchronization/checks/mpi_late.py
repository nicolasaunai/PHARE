"""2D moving shock on several numbers of ranks: plasma behind the shock at late times, fine level position"""
import h5py,sys,numpy as np
def prof(r,fn,t,c=None):
    S={}
    with h5py.File(f'runs/{r}/ions_pop_protons_{fn}.h5') as f:
        k=min(f['t'],key=lambda k:abs(float(k)-t)); g=f['t'][k]
        for p in g['pl0'].values():
            a=p[[q for q in p if c is None or q.endswith('_'+c)][0]][:]; nb=[int(v) for v in p.attrs['nbrCells']]; o=round(float(p.attrs['origin'][0])/.5); a=a[tuple(slice((s-n-1)//2,(s-n-1)//2+n) for s,n in zip(a.shape,nb))]
            for i,v in enumerate(a): S.setdefault(o+i,[]).append(v)
        L=sorted({(float(p.attrs['origin'][0]),float(p.attrs['origin'][0])+p.attrs['nbrCells'][0]*.25) for p in g['pl1'].values()}) if 'pl1' in g else []
    return np.array([np.concatenate(S[i]).mean() for i in sorted(S)]),(L[0][0],max(v[1] for v in L)) if L else None
for r in sys.argv[2:]:
    o=''
    for t in map(float,sys.argv[1].split(',')):
        n,L=prof(r,'density',t); F=[prof(r,'flux',t,c)[0] for c in 'xyz']; M=[prof(r,'momentum_tensor',t,c+c)[0] for c in 'xyz']; T=sum(M[i]/n-(F[i]/n)**2 for i in range(3))/3; x=np.arange(len(n))*.5; k=(x>=36)&(x<=44); o+=f' | t={t:g} n {n[k].mean():.3f} T {T[k].mean():.3f} level {L}'
    print(r,o)
