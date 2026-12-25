import particles as ph,numpy as np,sys
def tv(a,wa,b,wb,h=.5,L=10):
    e=np.arange(-L,L+h/2,h); H=lambda v,w:np.histogram2d(np.clip(v[:,0],-L+.01,L-.01),np.clip(v[:,1],-L+.01,L-.01),bins=[e,e],weights=w)[0]/w.sum(); return 50*np.abs(H(a,wa)-H(b,wb)).sum()
rng=np.random.default_rng(1)
def cmp(A,B,lo,hi):
    (x0,v0,w0,*_),(x1,v1,w1,*_)=A,B; a=(x0>=lo)&(x0<hi); b=(x1>=lo)&(x1<hi); p,wp,q,wq=v0[a],w0[a],v1[b],w1[b]; s=tv(p,wp,q,wq); V=np.r_[p,q]; W=np.r_[wp/wp.mean(),wq/wq.mean()]; z=[]
    for _ in range(20): k=rng.permutation(len(V)); z.append(tv(V[k[:len(p)]],W[k[:len(p)]],V[k[len(p):]],W[k[len(p):]]))
    T=lambda v,w:sum(np.average(v[:,i]**2,weights=w)-np.average(v[:,i],weights=w)**2 for i in range(3))/3
    return f'{s:4.0f}/{np.mean(z):2.0f} T {T(p,wp):.2f} {T(q,wq):.2f}'
