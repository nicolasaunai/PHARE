"""shock position against time (Bz crosses 1.8 from upstream, finest level), mean over seeds: spos.py prefix ..."""
import h5py,json,sys,glob,numpy as np
def pos(r):
    P=json.load(open(f'runs/{r}/params.json')); o=[]
    with h5py.File(f'runs/{r}/EM_B.h5') as f:
        for t in sorted(f['t'],key=float):
            g=f['t'][t]; l='pl1' if P['level'] in('fine','tagging') else 'pl0'; h=P['dx']/(1 if P['level']=='coarse' else 2); X=[];V=[]
            for p in g[l].values():
                a=p[[k for k in p if k.endswith('_z')][0]][:].ravel(); nb=int(p.attrs['nbrCells'][0]); q=(len(a)-nb)//2; X.append(p.attrs['origin'][0]-P['x0']+(np.arange(nb)+.5)*h);V.append(a[q:q+nb])
            X=np.concatenate(X);V=np.concatenate(V);i=np.argsort(X);X,V=X[i],V[i];m=X<11.9;V=np.convolve(V[m],np.ones(3)/3,'same');o.append(X[m][1:-1][V[1:-1]>1.8].max())
    return np.array(o),P
for g in sys.argv[1:]:
    a=[pos(r[5:-12]) for r in sorted(glob.glob(f'runs/{g}_s*/params.json'))]; e=a[0][1]['every_out']; q=np.array([x[0] for x in a]); k=int(round(2.5/e)); m=q.shape[1]//k
    b=q[:,:m*k].reshape(len(q),m,k).mean(2); print(f'{g:14s}',' '.join(f'{v:5.2f}' for v in b.mean(0)),' +-%.2f'%(b.std(0,ddof=1).mean()/len(q)**.5))
