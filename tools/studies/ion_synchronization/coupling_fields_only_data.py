import h5py,numpy as np,sys,json
from concurrent.futures import ProcessPoolExecutor
R='CPL_u'; P=json.load(open(f'runs/{R}/params.json')); h=P['dx']/2; nx=int(round(P['L']/h)); steps=int(round(P['tend']/P['dt']))+1
def rd(a):
    fn,comp,dual=a; o=np.empty((steps,nx+(not dual)))
    with h5py.File(f'runs/{R}/{fn}.h5') as f:
        g=f['t']; K=sorted(g,key=float); assert len(K)==steps,(len(K),steps)
        for q,t in enumerate(K):
            for p in g[t]['pl0'].values():
                d=p[[k for k in p if comp is None or k.endswith('_'+comp)][0]][:]; nb=int(p.attrs['nbrCells'][0]); m=nb+(not dual); G=(len(d)-m)//2; i=int(round(p.attrs['origin'][0]/h)); o[q,i:i+m]=d[G:G+m]
    return o
if __name__=='__main__':
    A=[('EM_E','x',1),('EM_E','y',0),('EM_B','z',1),('ions_pop_protons_density',None,0),('ions_pop_protons_flux','x',0),('ions_pop_protons_flux','y',0)]
    with ProcessPoolExecutor(3) as ex: Ex,Ey,Bz,n,fx,fy=ex.map(rd,A)
    dual=lambda a:.5*(a[:,::2]+a[:,1::2]); fw=lambda a:(lambda p:.25*np.roll(p,1,1)[:,::2]+.5*p[:,::2]+.25*np.roll(p,-1,1)[:,::2])(a[:,:-1])
    np.savez('runs/CPL_u/master.npz',Ex=dual(Ex),Ey=Ey[:,:-1:2],Bz=dual(Bz),N=fw(n),Fx=fw(fx),Fy=fw(fy),Tf=0,xf=0); np.savez('runs/CPL_u/masterf.npz',Ex=Ex.astype('f4'),Ey=Ey[:,:-1].astype('f4'),Bz=Bz.astype('f4'),N=n[:,:-1].astype('f4'),Fx=fx[:,:-1].astype('f4'),Fy=fy[:,:-1].astype('f4')); print('ok',Ex.shape,np.isfinite(Ex).all())
