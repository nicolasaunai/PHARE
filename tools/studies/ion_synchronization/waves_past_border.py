"""1D: waves and temperature past the border on bins of W di (same bins for fine and coarse runs), seeds spread.
wv.py LO HI prefix_mode ...   window x-x0 in [LO,HI], last third of the run"""
import json,h5py,sys,glob,numpy as np
from concurrent.futures import ProcessPoolExecutor
LO,HI=float(sys.argv[1]),float(sys.argv[2]); W=2.
def prof(r,fn,comp=None):
    P=json.load(open(f'runs/{r}/params.json')); h=P['dx']/(2 if P['level']=='uniform' else 1); out=[]
    with h5py.File(f'runs/{r}/{fn}.h5') as f:
        for t in sorted(f['t'],key=float):
            if float(t)<(float(__import__("os").environ.get("TMIN",0)) or P["tend"]*2/3)-1e-6: continue
            X=[];V=[]
            for p in f['t'][t]['pl0'].values():
                a=p[[k for k in p if comp is None or k.endswith('_'+comp)][0]][:].ravel(); nb=int(p.attrs['nbrCells'][0]); g=(len(a)-nb-1)//2; a=a[g:g+nb+1]; X.append(float(p.attrs['origin'][0])-P['x0']+(np.arange(nb)+.5)*h); V.append((a[1:]+a[:-1])/2)
            X=np.concatenate(X);V=np.concatenate(V); k=((X-LO)//W).astype(int); m=(X>LO)&(X<HI); out.append(np.bincount(k[m],V[m])/np.bincount(k[m]))
    return np.array(out),W/h*P['ppc']
def one(r):
    N='ions_pop_protons_'; n,npb=prof(r,N+'density'); F=[prof(r,N+'flux',c)[0]/n for c in 'xyz']; M=[prof(r,N+'momentum_tensor',c+c)[0]/n for c in 'xyz']; T=np.mean([M[i]-F[i]**2 for i in range(3)],0)
    v=n.var()/n.mean()**2
    return dict(T=T.mean(),n=n.mean(),Vx=F[0].mean(),nw=np.sqrt(v),nw_c=np.sqrt(max(v-1/(npb*n.mean()),0)),Tw=T.std()/T.mean())
if __name__=='__main__':
    G={g:sorted(r[5:-12] for r in glob.glob(f'runs/{g}_s*/params.json')) for g in sys.argv[3:]}; R=[r for v in G.values() for r in v]
    with ProcessPoolExecutor(4) as p: O=dict(zip(R,p.map(one,R)))
    U=[g for g in G if 'uniform' in g][0]; ref={k:np.mean([O[r][k] for r in G[U]]) for k in O[R[0]]}; print('ref',{k:round(float(v),3) for k,v in ref.items()})
    for g,v in G.items():
        if v: print(f'{g:16s}{len(v):2d}',' '.join(f"{k} {np.mean(e):+6.1f}±{np.std(e,ddof=min(1,len(e)-1))/len(e)**.5:.1f}" for k in ref for e in [[100*(O[r][k]/ref[k]-1) for r in v]]))
