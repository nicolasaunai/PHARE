"""2D shock followed by the fine level: errors in the plasma the level has left behind.
Frame of the box: the downstream plasma is nearly at rest and the shock moves at +shift."""
import h5py,json,sys,os,numpy as np
from concurrent.futures import ProcessPoolExecutor
X0=60.; LO=66.
def lev(r,fn,t,l,comp=None):
    """field of level l on cells of that level averaged in y -> dict x: mean, for the domain nodes"""
    P=json.load(open('V_par.json')) ; h=(.25 if 'uniform' in r else .5)/2**l; acc={}
    with h5py.File(f'runs/{r}/{fn}.h5') as f:
        k=min(f['t'],key=lambda k:abs(float(k)-t)); g=f['t'][k]
        for p in (g[f'pl{l}'].values() if f'pl{l}' in g else []):
            a=p[[q for q in p if comp is None or q.endswith('_'+comp)][0]][:]; nb=p.attrs['nbrCells']; o=p.attrs['origin']; d=0 if fn=='EM_B' else 1
            nx=int(nb[0])+d; gx=(a.shape[0]-nx)//2; gy=(a.shape[1]-int(nb[1])-d)//2; b=a[gx:gx+nx,gy:gy+int(nb[1])]
            for i in range(nx): acc.setdefault(round((o[0]+(i+.5*(1-d))*h)/h*2),{})[round(o[1]/h)]=b[i]
    return {k*h/2:np.concatenate([v[j] for j in sorted(v)]) for k,v in acc.items()}
def fine(r,t):
    with h5py.File(f'runs/{r}/ions_pop_protons_density.h5') as f:
        k=min(f['t'],key=lambda k:abs(float(k)-t)); g=f['t'][k]; P=g['pl1'].values() if 'pl1' in g else []
        iv=[]
        for a,b in sorted({(float(p.attrs['origin'][0]),float(p.attrs['origin'][0])+int(p.attrs['nbrCells'][0])*.25) for p in P}):
            if iv and a<=iv[-1][1]+1e-9: iv[-1][1]=max(b,iv[-1][1])
            else: iv.append([a,b])
    return iv
def cells(a,LO=LO):
    """profiles averaged in y of level 0, in bins of .5, in the cells the fine level has left"""
    r,t=a; hi=X0+2*t-16; N='ions_pop_protons_'; n=lev(r,N+'density',t,0); F=[lev(r,N+'flux',t,0,c) for c in 'xyz']; M=[lev(r,N+'momentum_tensor',t,0,c+c) for c in 'xyz']; B=lev(r,'EM_B',t,0,'z'); f=[] if 'uniform' in r else fine(r,t); out={}
    for x in n:
        if abs(2*x-round(2*x))>1e-6 or not LO<=x<=hi or any(u-.6<x<v+.6 for u,v in f): continue
        V=[F[i][x]/n[x] for i in range(3)]; T=[M[i][x]/n[x]-V[i]**2 for i in range(3)]; b=.5*(B[min(B,key=lambda y:abs(y-x+.1))].mean()+B[min(B,key=lambda y:abs(y-x-.1))].mean())
        out[x]=[np.mean(T),(T[0].mean()+T[1].mean())/2,T[2].mean(),n[x].mean(),b,V[0].mean()-2,V[1].mean()]
    return out,f
if __name__=='__main__':
    K=('T','Tperp','Tpar','n','Bz','Vx','Vy'); ts=[float(t) for t in sys.argv[1].split(',')]; R=[r for r in(('V_' if m=='uniform' else 'N_')+f'{m}_s{s}' for m in('uniform','none','pair','pairev10','shape') for s in(1,2)) if os.path.exists(f'runs/{r}/params.json')]
    J=[(r,t) for r in R for t in ts]
    with ProcessPoolExecutor(4) as p: O=dict(zip(J,p.map(cells,J)))
    U=[r for r in R if 'uniform' in r]; res={}
    for r in R:
        a=[];u=[]
        for t in ts:
            for x,v in O[r,t][0].items():
                if all(x in O[z,t][0] for z in U): a.append(v); u.append(np.mean([O[z,t][0][x] for z in U],0))
        if not a: print(r,'no cell'); continue
        A,Q=np.mean(a,0),np.mean(u,0); e={k:100*(A[i]/Q[i]-1) for i,k in enumerate(K)}; e["Vy"]=100*(A[6]-Q[6])/abs(Q[5]); res[r]=dict({k:float(v) for k,v in e.items()},cells=len(a)/len(ts)/2)
        print(f'{r:14s}',' '.join(f'{k} {v:+.1f}' for k,v in e.items()),f'| di left behind, mean over dumps {len(a)/len(ts)/2:.1f} | ref T {Q[0]:.2f} | fine at the end',O[r,ts[-1]][1])
    json.dump(res,open('mv2.json','w'))
