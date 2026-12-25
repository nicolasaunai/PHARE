"""every quantity past the border, 1D (A_*) or 2D (T_*), against fine cells everywhere"""
import sys, os, json, h5py, numpy as np
from concurrent.futures import ProcessPoolExecutor
def load(name,fn,comp):
    P=json.load(open(f'runs/{name}/params.json')); h=P['dx']/(2 if P['level']=='uniform' else 1); out=[]; ts=[]
    with h5py.File(f'runs/{name}/{fn}.h5') as f:
        g=f['t']
        for t in sorted(g,key=float):
            if float(t)<P['tend']*2/3-1e-6: continue
            acc={}
            for p in g[t]['pl0'].values():
                a=p[[k for k in p if comp is None or k.endswith('_'+comp)][0]][:]; nb=p.attrs['nbrCells']; o=p.attrs['origin']; d1=a.ndim==1
                if d1: a=a[:,None]
                dual=fn=='EM_B'
                nx=nb[0]+(0 if dual else 1); gx=(a.shape[0]-nx)//2
                if d1: b=a[gx:gx+nx]
                else: gy=(a.shape[1]-nb[1]-(0 if dual else 1))//2; b=a[gx:gx+nx,gy:gy+nb[1]]
                for i in range(nx): acc.setdefault(round(o[0]/h)+i,{})[0 if d1 else round(o[1]/h)]=b[i]
            k=sorted(acc); out.append(np.array([np.concatenate([acc[i][j] for j in sorted(acc[i])]) for i in k])); ts.append(float(t))
    x=(np.array(k)+(.5 if dual else 0))*h-P['x0']; m=(x>=-28)&(x<=-10); return np.array(out)[:,m]
def one(name):
    n=load(name,'ions_pop_protons_density',None); F=[load(name,'ions_pop_protons_flux',c)/n for c in 'xyz']; M=[load(name,'ions_pop_protons_momentum_tensor',c+c)/n for c in 'xyz']; B=load(name,'EM_B','z'); T=[M[i]-F[i]**2 for i in range(3)]
    def rms(a): # size of the structures larger than 1 di, relative to the mean
        k=5 if json.load(open(f'runs/{name}/params.json'))['level']=='uniform' else 3; q=np.apply_along_axis(lambda z:np.convolve(z,np.ones(k)/k,'valid'),1,a); return q.std()/a.mean()
    return dict(n=n.mean(),Vx=F[0].mean(),Vy=F[1].mean(),Txx=T[0].mean(),Tyy=T[1].mean(),Tzz=T[2].mean(),T=np.mean(T),Bz=B.mean(),Pi=(n*np.mean(T,0)).mean(),n_waves=rms(n),B_waves=rms(B))
if __name__=='__main__':
    c=sys.argv[1]; N={f'{c}_{m}_s{s}':(m,s) for m in('uniform','none','draw','pair','shape') for s in range(1,13) if os.path.exists(f'runs/{c}_{m}_s{s}/EM_B.h5') and os.path.exists(f'runs/{c}_{m}_s{s}/params.json')}
    with ProcessPoolExecutor(2) as p: R=dict(zip(N,p.map(one,N)))
    ref={k:np.mean([R[r][k] for r in R if N[r][0]=='uniform']) for k in next(iter(R.values()))}; print(c,'ref',{k:round(float(v),3) for k,v in ref.items()})
    for m in('uniform','none','draw','pair','shape'):
        q=[R[r] for r in R if N[r][0]==m]
        if q: print(f'{m:8s}{len(q):2d}',' '.join(f"{k} {np.mean([100*(z[k]/ref[k]-1) for z in q]):+.1f}({np.std([100*(z[k]/ref[k]-1) for z in q],ddof=min(1,len(q)-1)):.1f})" for k in ref if k!='Vy'),'Vy/abs',round(float(np.mean([z['Vy'] for z in q])),3))
    json.dump(dict(ref={k:float(v) for k,v in ref.items()},R={r:{k:float(v) for k,v in z.items()} for r,z in R.items()}),open(f'allq_{c}.json','w'))
