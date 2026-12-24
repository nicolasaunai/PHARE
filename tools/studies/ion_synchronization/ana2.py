"""2D shock runs: y averages, same measures as in 1D"""
import h5py, numpy as np, json, sys, os
def load(name, fn, comp, level=0):
    P=json.load(open(f'runs/{name}/params.json')); h=P['dx']/(2 if P['level']=='uniform' else 1)/2**level; ts=[]; out=[]
    with h5py.File(f'runs/{name}/{fn}.h5') as f:
        g=f['t']
        for t in sorted(g,key=float):
            acc={}
            for p in g[t][f'pl{level}'].values():
                d=p[[k for k in p if comp is None or k.endswith('_'+comp)][0]][:]; o=p.attrs['origin']; nb=p.attrs['nbrCells']
                gx=(d.shape[0]-nb[0]-1)//2; gy=(d.shape[1]-nb[1]-1)//2; a=d[gx:gx+nb[0]+1,gy:gy+nb[1]] # primal, last y node belongs to the next patch
                for i in range(nb[0]+1): acc.setdefault((round(o[0]/h)+i),{})[round(o[1]/h)]=a[i]
            k=sorted(acc); out.append([np.concatenate([acc[i][j] for j in sorted(acc[i])]) for i in k]); ts.append(float(t))
    return np.array(ts),np.array(k)*h-P['x0'],np.array(out)   # time, x, y
def ions(name, level=0):
    t,x,n=load(name,'ions_pop_protons_density',None,level); T=0
    for i,c in enumerate('xyz'): T=T+load(name,'ions_pop_protons_momentum_tensor',c+c,level)[2]/n-(load(name,'ions_pop_protons_flux',c,level)[2]/n)**2
    return t,x,n,T/3
def measure(name,lo=-28,hi=-10):
    t,x,n,T=ions(name); k=(x>=lo)&(x<=hi); m=t>=t[-1]*2/3-1e-6; q=lambda a:a[m][:,k]
    return (q(n)*q(T)).mean()/q(n).mean(), q(T).mean(), q(n).mean(), (q(n).std(2)/q(n).mean(2)).mean(), 100*(n[-1,:-1].sum()/n[0,:-1].sum()-1), t, T[:,k].mean((1,2))
if __name__=='__main__':
    R={}
    for m in('uniform','none','half','pair','shape'):
        for s in(1,2):
            f=f'T_{m}_s{s}'
            if os.path.exists(f'runs/{f}/params.json'): R[f]=measure(f)
    r=np.mean([v[:4] for k,v in R.items() if 'uniform' in k],0) if any('uniform' in k for k in R) else np.ones(4)
    for k,v in R.items(): print(f'{k:14s} T {v[1]:.3f} n {v[2]:.3f} | dT {100*(v[1]/r[1]-1):+.1f}% dn {100*(v[2]/r[2]-1):+.1f}% | y-ripple of n {v[3]:.3f} | mass {v[4]:+.3f}% | wall {json.load(open(f"runs/{k}/params.json"))["wall"]:.0f}s |', v[6][::4].round(2))
