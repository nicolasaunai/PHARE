"""three levels: errors in level 1 past the level 2 border, and in level 0 past the level 1 border"""
import json,h5py,os,numpy as np
from concurrent.futures import ProcessPoolExecutor
Z=[(-17,-9),(-38,-20)]
def load(name,fn,comp):
    P=json.load(open(f'runs/{name}/params.json')); fine=P['level']!='three'; R={z:[] for z in Z}; cnt=[]
    with h5py.File(f'runs/{name}/{fn}.h5') as f:
        g=f['t']
        for t in sorted(g,key=float):
            if float(t)<20-1e-6: continue
            for z,l in zip(Z,('pl0','pl0') if fine else ('pl1','pl0')):
                h=P['dx']/(2 if fine else 1)/2**int(l[2]); a={}
                for p in g[t][l].values():
                    q=p[[k for k in p if comp is None or k.endswith('_'+comp)][0]][:]; dual=fn=='EM_B'; nx=int(p.attrs['nbrCells'][0])+(not dual); gx=(len(q)-nx)//2
                    x=p.attrs['origin'][0]+(np.arange(nx)+.5*dual)*h-P['x0']
                    a.update(zip(x.round(4),q[gx:gx+nx]))
                x=np.array(sorted(a)); R[z].append(np.array([a[i] for i in x])[(x>=z[0])&(x<=z[1])])
    return [np.array(R[z]) for z in Z]
def one(name):
    n=load(name,'ions_pop_protons_density',None); F=[load(name,'ions_pop_protons_flux',c) for c in 'xyz']; M=[load(name,'ions_pop_protons_momentum_tensor',c+c) for c in 'xyz']; B=load(name,'EM_B','z'); out=[]
    for i in(0,1):
        V=[f[i]/n[i] for f in F]; T=np.mean([M[c][i]/n[i]-V[c]**2 for c in range(3)],0); out.append(dict(T=T.mean(),n=n[i].mean(),Bz=B[i].mean(),Vx=V[0].mean(),Vy=V[1].mean()))
    return out
if __name__=='__main__':
    N=[f'A_uniform_s{s}' for s in range(1,6)]+[f'U1_s{s}' for s in(1,2,3)]+[f'L3_{m}_s{s}' for m in('none','pair','shape') for s in range(1,8) if os.path.exists(f'runs/L3_{m}_s{s}/params.json')]
    with ProcessPoolExecutor(4) as p: R=dict(zip(N,p.map(one,N)))
    res={}
    for i,z in enumerate(Z):
        ref={k:np.mean([R[r][i][k] for r in R if r[0]=='A']) for k in('T','n','Bz','Vx','Vy')}; print(['level 1, past the level 2 border','level 0, past the level 1 border'][i],z,{k:round(float(v),2) for k,v in ref.items()})
        for m in('A_uniform','U1','L3_none','L3_pair','L3_shape'):
            q=[R[r][i] for r in R if r.startswith(m)]
            if not q: continue
            e={k:[100*(v[k]/ref[k]-1) for v in q] for k in('T','n','Bz','Vx')}; e['Vy']=[100*(v['Vy']-ref['Vy'])/abs(ref['Vx']) for v in q]; res[f'{m}{i}']={k:[round(float(x),1) for x in v] for k,v in e.items()}
            print(f'  {m:10s}{len(q)}',' '.join(f'{k} {np.mean(v):+.1f}({np.std(v,ddof=1):.1f})' for k,v in e.items()),'T each',np.round(e['T'],1).tolist())
    json.dump(res,open('l3.json','w'))
