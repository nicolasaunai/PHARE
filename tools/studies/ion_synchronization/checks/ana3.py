"""3D shock runs, averaged over y and z, against 1D runs in the same box.
usage: ana3.py t0 t1 run ... ; hidden and fine ions at the same places, then the plasma behind and ahead of the level"""
import h5py,json,sys,os,numpy as np
def lev(r,l,t0,t1):
    P=json.load(open(f'runs/{r}/params.json')) if os.path.exists(f'runs/{r}/params.json') else json.load(open('runs/K3test/params.json')); h=P['dx']/(2 if P['level']=='uniform' else 1)/2**l; S={}
    def read(fn,c):
        with h5py.File(f'runs/{r}/ions_pop_protons_{fn}.h5') as f:
            for t in f['t']:
                if not t0-1e-6<=float(t)<=t1+1e-6: continue
                for p in f['t'][t][f'pl{l}'].values():
                    a=p[[k for k in p if c is None or k.endswith('_'+c)][0]][:]; nb=[int(v) for v in np.atleast_1d(p.attrs['nbrCells'])]; o=np.atleast_1d(p.attrs['origin'])
                    a=a[tuple(slice((s-n-1)//2,(s-n-1)//2+n+(d==0)) for d,(s,n) in enumerate(zip(a.shape,nb)))]
                    m=a.reshape(a.shape[0],-1).mean(1); w=a[0].size
                    for i,v in enumerate(m[:-1]): q=S.setdefault((fn,c,t,round(float(o[0])/h)+i),[0,0]); q[0]+=v*w; q[1]+=w
    read('density',None); [read('flux',c) for c in 'xyz']; [read('momentum_tensor',c+c) for c in 'xyz']
    A={k:v[0]/v[1] for k,v in S.items()}; ts=sorted({k[2] for k in A},key=float); xs=sorted({k[3] for k in A}); g=lambda fn,c:np.array([[A[fn,c,t,x] for x in xs] for t in ts])
    n=g('density',None); V=[g('flux',c)/n for c in 'xyz']; T=[g('momentum_tensor',c+c)/n-V[i]**2 for i,c in enumerate('xyz')]
    return np.array(xs)*h-P['x0'],n,sum(T)/3,V[0]
if __name__=='__main__':
    t0,t1=map(float,sys.argv[1:3])
    for r in sys.argv[3:]:
        x,n,T,V=lev(r,0,t0,t1); o=f'{r:14s}'
        z=lambda a,b:(lambda k:(n[:,k].mean(),(n*T)[:,k].mean()/n[:,k].mean()))((x>=a)&(x<=b))
        o+=' behind -14..-5: n %.3f T %.3f'%z(-14,-5)+' | ahead 9..14: n %.3f T %.3f'%z(9,14)
        try:
            X,N,Q,_=lev(r,1,t0,t1); c={round(v*4):i for i,v in enumerate(X)}; s=N.copy(); m=[(i,c[round(v*4)]) for i,v in enumerate(x) if round(v*4) in c and round(v*4)-1 in c and round(v*4)+1 in c]
            f=lambda a:np.array([[.25*a[j,k-1]+.5*a[j,k]+.25*a[j,k+1] for i,k in m] for j in range(len(a))]).mean(0); i=[p[0] for p in m]; o+=' | hidden vs fine: n %.1f%% T %.1f%%'%(100*np.sqrt(np.mean((n.mean(0)[i]/f(N)-1)**2)),100*np.sqrt(np.mean(((n*T).mean(0)[i]/n.mean(0)[i]/(f(N*Q)/f(N))-1)**2)))
        except (KeyError,ValueError) as e: pass
        print(o)
