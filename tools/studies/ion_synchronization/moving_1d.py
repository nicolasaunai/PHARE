"""1D moving level: plasma left behind (fine level gone), against the mean of the all-fine runs. bins of 2 di"""
import h5py,json,glob,sys,numpy as np
from concurrent.futures import ProcessPoolExecutor
A,B,W=float(sys.argv[1]),float(sys.argv[2]),2.; T0=float(sys.argv[3]); N='ions_pop_protons_'
def prof(a):
    r,fn,c=a; P=json.load(open(f'runs/{r}/params.json')); h=P['dx']/(2 if P['level']=='uniform' else 1); out=[]
    with h5py.File(f'runs/{r}/{fn}.h5') as f:
        for t in sorted(f['t'],key=float):
            if float(t)<T0-1e-6: continue
            s=np.zeros(4000);w=np.zeros(4000)
            for p in f['t'][t]['pl0'].values():
                a=p[[k for k in p if c is None or k.endswith('_'+c)][0]][:].ravel(); nb=int(p.attrs['nbrCells'][0]); g=(len(a)-nb-1)//2; a=a[g:g+nb+1]; x=float(p.attrs['origin'][0])+(np.arange(nb)+.5)*h; k=(x/W).astype(int); v=(a[1:]+a[:-1])/2; np.add.at(s,k,v);np.add.at(w,k,1)
            out.append(s[int(A/W):int(B/W)]/w[int(A/W):int(B/W)])
    return np.array(out)
def one(r):
    n=prof((r,N+'density',None)); F=[prof((r,N+'flux',c))/n for c in 'xyz']; M=[prof((r,N+'momentum_tensor',c+c))/n for c in 'xyz']; D=[M[i]-F[i]**2 for i in range(3)]
    return np.array([n,F[0],np.mean(D,0),D[0]])
if __name__=='__main__':
    G=['uniform','none','pair0','draw0','draw1','draw2','draw4','draw8','shape4']; R=[p.split('/')[1] for p in sorted(glob.glob('runs/M1_*/params.json'))]; R=[r for r in R if r.split('_')[1] in G]
    with ProcessPoolExecutor(2) as p: O=dict(zip(R,p.map(one,R)))
    U=[r for r in R if 'uniform' in r]
    for g in G:
        v=[r for r in R if f'M1_{g}_' in r]
        if not v: continue
        e=[]
        for r in v:
            ref=np.mean([O[u] for u in U if u!=r],0); d=O[r]-ref; s=ref.copy(); s[1]=2.; d=d/s*100
            e.append([np.sqrt((d[i]**2).mean()) for i in range(4)]+[d[i].mean() for i in range(4)])
        e=np.array(e); m=e.mean(0); s=e.std(0,ddof=min(1,len(e)-1))/len(e)**.5
        print(f'{g:8s}{len(v)}  rms n {m[0]:.1f} Vx {m[1]:.1f} T {m[2]:.1f} Txx {m[3]:.1f}  | mean '+' '.join(f'{q} {m[4+i]:+.1f}±{s[4+i]:.1f}' for i,q in enumerate(('n','Vx','T','Txx'))))
