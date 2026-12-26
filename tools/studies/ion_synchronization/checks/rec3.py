"""3D Harris sheet with tagging: hidden against fine ions on small cubes, mass, number of ions"""
import h5py,sys,numpy as np
def level(r,t,l,h):
    P='ions_pop_protons_'; o=None; w=None
    N=[(40*2**l),(60*2**l),(20*2**l)]
    def rd(fn,c):
        A=np.zeros(N); W=np.zeros(N,bool)
        with h5py.File(f'runs/{r}/{P}{fn}.h5') as f:
            k=min(f['t'],key=lambda k:abs(float(k)-t)); g=f['t'][k]
            for p in g[f'pl{l}'].values():
                a=p[[q for q in p if c is None or q.endswith('_'+c)][0]][:]; nb=[int(v) for v in p.attrs['nbrCells']]; i0=[round(float(v)/h) for v in p.attrs['origin']]
                a=a[tuple(slice((s-n-1)//2,(s-n-1)//2+n+1) for s,n in zip(a.shape,nb))]
                for ax in range(3): a=.5*(np.take(a,range(a.shape[ax]-1),ax)+np.take(a,range(1,a.shape[ax]),ax))  # cell means of the order 1 deposit
                s=tuple(slice(i,i+n) for i,n in zip(i0,nb)); A[s]=a; W[s]=1
        return A,W
    n,W=rd('density',None); F=[rd('flux',c)[0] for c in 'xyz']; M=[rd('momentum_tensor',c+c)[0] for c in 'xyz']; return n,F,M,W
def co(a,k): 
    s=[v//k for v in a.shape]; return a.reshape(s[0],k,s[1],k,s[2],k).mean((1,3,5))
for r in sys.argv[2:]:
    for t in map(float,sys.argv[1].split(',')):
        c=level(r,t,0,.4)
        try: f=level(r,t,1,.2)
        except KeyError: print(r,t,'no fine level'); continue
        b=4; k=co(f[3].astype(float),2*b)>.999; k=k&True
        T=lambda q,m:(sum(co(q[2][i],m) for i in range(3))-sum(co(q[1][i],m)**2/co(q[0],m) for i in range(3)))/3/co(q[0],m)
        nc,nf=co(c[0],b)[k],co(f[0],2*b)[k]; Tc,Tf=T(c,b)[k],T(f,2*b)[k]
        print(f'{r} t={t} fine level covers {100*f[3].mean():.0f}% | cubes of {b} coarse cells: {k.sum()} | hidden-fine rms n {100*np.sqrt(np.mean((nc/nf-1)**2)):.1f}% T {100*np.sqrt(np.mean((Tc/Tf-1)**2)):.1f}% mean n {100*(nc.mean()/nf.mean()-1):+.2f}% T {100*(Tc.mean()/Tf.mean()-1):+.2f}% | mass on level 0 {c[0].mean():.5f}')
