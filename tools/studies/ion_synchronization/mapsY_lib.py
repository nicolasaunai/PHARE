"""temperature maps of the 2D runs with a moving level"""
import numpy as np,mv2
N='ions_pop_protons_'
def smooth(a,k):
    c=lambda z,p:np.convolve(np.pad(z,k//2,p),np.ones(k)/k,'valid'); return np.apply_along_axis(c,0,np.apply_along_axis(c,1,a,'wrap'),'edge')
def level(r,t,l,dx,g):
    n=mv2.lev(r,N+'density',t,l); F=[mv2.lev(r,N+'flux',t,l,c) for c in 'xyz']; M=[mv2.lev(r,N+'momentum_tensor',t,l,c+c) for c in 'xyz']; x=np.array(sorted(n)); ny=round(8/dx)
    a=np.array([np.mean([M[i][k]/n[k]-(F[i][k]/n[k])**2 for i in range(3)],0)[:ny] for k in x]); a=smooth(a,int(round(1.25/dx))//2*2+1); y=np.arange(ny+1)*dx; gy=(np.arange(32)+.5)*.25
    b=np.stack([np.interp(g,x,a[:,j]) for j in range(ny)]); b=np.vstack([b,b[:1]]); return np.stack([np.interp(gy,y,b[:,i]) for i in range(len(g))],1)
def map2(r,t,uniform,X):
    g=np.arange(*X,.25)+.125; a=level(r,t,0,.25 if uniform else .5,g); iv=[] if uniform else mv2.fine(r,t)
    if iv:
        b=level(r,t,1,.25,g)
        for p,q in iv: m=(g>p)&(g<q); a[:,m]=b[:,m]
    return a,iv
