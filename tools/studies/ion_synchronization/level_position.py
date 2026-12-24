"""where the fine level is, against the shock: lvl.py run ..."""
import h5py,sys,json,numpy as np
for r in sys.argv[1:]:
    with h5py.File(f'runs/{r}/ions_pop_protons_density.h5') as f:
        for k in sorted(f['t'],key=float):
            g=f['t'][k]; P=list(g['pl1'].values()) if 'pl1' in g else []
            c=sorted({(float(p.attrs['origin'][0]),float(p.attrs['origin'][0])+int(p.attrs['nbrCells'][0])*.25) for p in P}); iv=[]
            for a,b in c:
                if iv and a<=iv[-1][1]+1e-9: iv[-1][1]=max(b,iv[-1][1])
                else: iv.append([a,b])
            n=sum(int(np.prod(p.attrs['nbrCells'])) for p in P); print(r,'t',k[:5],'fine x',iv,'cells',n,'full width' if iv and abs(n-sum(b-a for a,b in iv)*4*32)<1 else 'partial width')
