"""time averaged balance across a fixed border, 1D: bal.py group x0 x1 [tmin]; finest data everywhere, bins of 2 di"""
import h5py,json,sys,glob,numpy as np
from concurrent.futures import ProcessPoolExecutor
def fld(r,fn,comp,tmin,W=2.,LO=-40.,HI=12.):
    P=json.load(open(f'runs/{r}/params.json')); out=[]
    with h5py.File(f'runs/{r}/{fn}.h5') as f:
        for t in sorted(f['t'],key=float):
            if float(t)<tmin: continue
            S=np.zeros(int((HI-LO)/W));C=S.copy(); cov=[]
            for l in('pl1','pl0'):
                if l not in f['t'][t]: continue
                h=P['dx']/(2 if P['level']=='uniform' or l=='pl1' else 1)
                for p in f['t'][t][l].values():
                    a=p[[k for k in p if comp is None or k.endswith('_'+comp)][0]][:].ravel(); nb=int(p.attrs['nbrCells'][0]); d=0 if fn=='EM_B' else 1; g=(len(a)-nb-d)//2; a=a[g:g+nb+d]; a=(a[1:]+a[:-1])/2 if d else a
                    x=p.attrs['origin'][0]-P['x0']+(np.arange(nb)+.5)*h; m=(x>LO)&(x<HI)
                    if l=='pl0':
                        for u,v in cov: m&=~((x>u)&(x<v))
                    else: cov.append((x[0]-h,x[-1]+h))
                    k=((x[m]-LO)//W).astype(int); np.add.at(S,k,a[m]*h); np.add.at(C,k,h)
            out.append(S/C)
    return np.array(out)
def one(a):
    r,tmin=a; N='ions_pop_protons_'; n=fld(r,N+'density',None,tmin); Fx=fld(r,N+'flux','x',tmin); Fy=fld(r,N+'flux','y',tmin); M={c:fld(r,N+'momentum_tensor',c,tmin) for c in('xx','yy','xy')}; B=fld(r,'EM_B','z',tmin); m=lambda q:q.mean(0)
    return dict(n=m(n),B=m(B),Bon=m(B/n),Fx=m(Fx),Pxx=m(M['xx']),Pyy=m(M['yy']),Mxy=m(M['xy']),Ptot=m(M['xx']+.2*n+B*B/2),Txx=m(M['xx']/n-(Fx/n)**2),Tyy=m(M['yy']/n-(Fy/n)**2),Vy=m(Fy/n))
if __name__=='__main__':
    tmin=float(sys.argv[1]); G=sys.argv[2:]; print('x      ',' '.join(f'{x:6.0f}' for x in range(-29,-2,2)))
    with ProcessPoolExecutor(2) as p:
        R={g:list(p.map(one,[(r[5:-12],tmin) for r in sorted(glob.glob(f'runs/{g}_s*/params.json'))])) for g in G}
    for k in R[G[0]][0]:
        for g in G: a=np.array([q[k] for q in R[g]])[:,5:19]; print(f'{k:5s}{g[-7:]:8s}',' '.join(f'{v:6.2f}' for v in a.mean(0)),' +-%.2f'%(a.std(0,ddof=1).mean()/len(a)**.5))
