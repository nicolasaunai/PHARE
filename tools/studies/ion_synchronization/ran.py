"""reconnection runs: readers and measures. fields are on the nodes of a level, nan where the level is absent"""
import h5py,json,numpy as np
N='ions_pop_protons_'
def par(r): return json.load(open(f'runs/{r}/params.json'))
def pick(f,t): return f['t'][min(f['t'],key=lambda k:abs(float(k)-t))]
def shape(r):
    P=par(r) if __import__('os').path.exists(f'runs/{r}/params.json') else dict(nx=64,ny=32,dx=.8) if r.startswith('RX') else CFG; m=2 if r.startswith(('RU','RT_uniform')) else 1; return P['nx']*m,P['ny']*m,P['dx']/m
CFG=dict(nx=128,ny=64,dx=.4)
def field(r,fn,t,l=0,comp=None):
    nx,ny,h=shape(r); nx,ny,h=nx*2**l,ny*2**l,h/2**l; a=np.full((nx+1,ny+1),np.nan)
    with h5py.File(f'runs/{r}/{fn}.h5') as f:
        g=pick(f,t)
        if f'pl{l}' not in g: return a
        for p in g[f'pl{l}'].values():
            q=p[[k for k in p if comp is None or k.endswith('_'+comp)][0]][:]; n=[int(v) for v in p.attrs['nbrCells']]; i,j=(int(round(v/h)) for v in p.attrs['origin'])
            s=[]
            for d in(0,1): # node or centre, in each direction
                pr=1 if (q.shape[d]-n[d])%2 else 0; G=(q.shape[d]-n[d]-pr)//2; s.append((G,n[d]+pr))
            a[i:i+s[0][1],j:j+s[1][1]]=q[s[0][0]:sum(s[0]),s[1][0]:sum(s[1])]
    return a
def moments(r,t,l=0):
    n=field(r,N+'density',t,l); F=[field(r,N+'flux',t,l,c)/n for c in 'xyz']; T=np.mean([field(r,N+'momentum_tensor',t,l,c+c)/n-V**2 for c,V in zip('xyz',F)],0); return dict(n=n,T=T,Vx=F[0],Vy=F[1],Vz=F[2])
def best(r,t):
    """finest data everywhere, on the coarse nodes; also where the fine level is"""
    if r.startswith('RU'): m=moments(r,t); return {k:smooth(v)[::2,::2] for k,v in m.items()},None
    a=moments(r,t); b=moments(r,t,1); cov=np.isfinite(b['n'][::2,::2])
    if cov.any(): a={k:np.where(cov,smooth(b[k])[::2,::2],a[k]) for k in a}
    return a,cov
def smooth(a): # full weighting, as the fine moments seen on coarse nodes
    p=np.pad(a,1,mode='edge'); w={(-1,-1):1,(-1,0):2,(-1,1):1,(0,-1):2,(0,0):4,(0,1):2,(1,-1):1,(1,0):2,(1,1):1}; S=W=0
    for (i,j),c in w.items():
        q=p[1+i:p.shape[0]-1+i,1+j:p.shape[1]-1+j]; o=np.isfinite(q); S=S+np.where(o,q,0)*c; W=W+o*c
    return np.where(np.isfinite(a),S/np.maximum(W,1),np.nan)
def ions(r,t,l):
    h=shape(r)[2]/2**l
    with h5py.File(f'runs/{r}/{N}domain.h5') as f:
        g=pick(f,t)
        if f'pl{l}' not in g: return np.zeros((0,2)),np.zeros((0,3)),np.zeros(0)
        z=[((p['iCell'][:]+p['delta'][:])*h,p['v'][:],p['weight'][:,0]*h*h) for p in g[f'pl{l}'].values()]
    return tuple(np.concatenate(q) for q in zip(*z))
def boxes(r,t):
    h=shape(r)[2]/2
    with h5py.File(f'runs/{r}/{N}density.h5') as f:
        g=pick(f,t); return [(*p.attrs['origin'],*(p.attrs['origin']+p.attrs['nbrCells']*h)) for p in g['pl1'].values()] if 'pl1' in g else []
def desync(r,t,b=.8,band=1.6):
    """hidden coarse ions against the fine ions at the same place, on squares of b di: density, temperature, velocity. border = squares within band of the border of the level"""
    from scipy.ndimage import binary_erosion
    nx,ny,h=shape(r); K=(int(round(nx*h/b)),int(round(ny*h/b))); M=[]
    for l in(0,1):
        x,v,w=ions(r,t,l); k=np.clip((x//b).astype(int),0,np.array(K)-1); k=k[:,0]*K[1]+k[:,1]; H=lambda q:np.bincount(k,w*q,K[0]*K[1]).reshape(K); n=H(1.); c=np.bincount(k,minlength=K[0]*K[1]).reshape(K)
        V=[H(v[:,i])/np.where(n>0,n,1) for i in range(3)]; T=sum(H(v[:,i]**2)/np.where(n>0,n,1)-V[i]**2 for i in range(3))/3; M.append((n/b/b,T,V,c))
    cov=np.zeros(K,int); X=(np.arange(K[0])+.5)*b; Y=(np.arange(K[1])+.5)*b
    fine=np.zeros((nx,ny),bool)
    for x0,y0,x1,y1 in boxes(r,t): fine[int(round(x0/h)):int(round(x1/h)),int(round(y0/h)):int(round(y1/h))]=1
    m=int(round(b/h)); cov=fine.reshape(K[0],m,K[1],m).all((1,3)); inn=binary_erosion(np.pad(cov,2,mode='wrap'),iterations=int(round(band/b)))[2:-2,2:-2]&cov
    return dict(M=M,cov=cov,edge=cov&~inn,X=X,Y=Y)
def drms(D,s):
    (n0,T0,V0,_),(n1,T1,V1,_)=D['M']; e=lambda a:float(np.sqrt(np.mean(a[s]**2))); return dict(n=100*e((n0-n1)/n1),T=100*e((T0-T1)/T1),V=e(np.sqrt(sum((p-q)**2 for p,q in zip(V0,V1)))), dn=100*float((n0[s].sum()/n1[s].sum())-1),dT=100*float((n0*T0)[s].sum()/n0[s].sum()/((n1*T1)[s].sum()/n1[s].sum())-1))
