"""keep half of the ions of a cell, change only weights, so that chosen sums over the cell are exact and everything
else is right on average. Move the weights along a null vector of the constraints, one way or the other at random,
until one weight is zero; repeat. With mass as only constraint and groups of two this is `pair`."""
import sys, numpy as np, particles as ph
def B(o,x): a=np.abs(x); return {1:np.where(a<1,1-a,0),2:np.where(a<.5,.75-a*a,np.where(a<1.5,.5*(1.5-a)**2,0)),3:np.where(a<1,2/3-a*a+a**3/2,np.where(a<2,(2-a)**3/6,0))}[o]
def order(v,i):
    n=len(i)
    if n<=2: return list(i)
    k=np.ptp(v[i],axis=0).argmax(); h=2*((n//2+1)//2)
    if h>=n: return list(i)
    i=i[np.argsort(v[i,k])]; return order(v,i[:h])+order(v,i[h:])
def rows(o,q,d,v): # constraints of the ions: shape at the nodes a cell touches, times 1, v, v^2
    n={1:(0,1),2:(-1,0,1,2),3:(-1,0,1,2)}[o] if o else (); S=np.stack([B(o,k-d) for k in n],-1) if o else np.ones(d.shape+(1,))
    r=[S]
    if q>=1: r+=[S*v[...,i:i+1] for i in range(3)]
    if q>=2: r+=[(v*v).sum(-1,keepdims=True)]
    return np.moveaxis(np.concatenate(r,-1),-1,-2)
def reduce(A,w,rng): # A (groups,K,G), w (groups,G) -> K ions left per group
    g,K,G=A.shape; w=w.copy(); act=np.tile(np.arange(K+1),(g,1)); I=np.arange(g)[:,None]
    for nxt in range(K+1,G+1):
        a=np.take_along_axis(A,act[:,None,:],2); a=a/np.maximum(np.linalg.norm(a,axis=2,keepdims=True),1e-300)
        c=np.linalg.svd(a)[2][:,-1,:]; x=w[I,act]; e=1e-12
        with np.errstate(divide='ignore',invalid='ignore'):
            up=np.where(c<-e,x/-c,np.inf); dn=np.where(c>e,x/c,np.inf)
        ku,kd=up.argmin(1),dn.argmin(1); tu,td=up.min(1),dn.min(1); f=rng.random(g)*(tu+td)<td
        x=np.maximum(x+np.where(f,tu,-td)[:,None]*c,0); k=np.where(f,ku,kd); x[I[:,0],k]=0; w[I,act]=x
        if nxt<G: act[I[:,0],k]=nxt
    return w
def main():
    rng=np.random.default_rng(1); x,v,w,_=ph.ions('PH_none',12,1); y=(x+150)/.5; C=np.floor(y).astype(int); cells=np.unique(C)[3:-3]; nodes=np.arange(cells[0]+3,cells[-1]-2)
    m=np.isin(C,cells); y,v,w,C=y[m],v[m],w[m],C[m]; print(len(w)/len(cells),'fine ions per coarse cell')
    O=[]; 
    for k in cells: i=np.where(C==k)[0]; O.append(i[order(v[i],np.arange(len(i)))])
    vth=np.array([np.sqrt(v[i].var(0).mean()) for i in O]); T0=vth**2
    dep=lambda o,f: np.array([(B(o,n-y)*f).sum() for n in nodes])
    for name,o,q in(('pair: mass',0,0),('density order 1',1,0),('density order 3',3,0),('density+flux order 1',1,1),('density+flux+energy order 1',1,2),('density+flux order 3',3,1),('density+flux+energy order 3',3,2)):
        K=rows(o,q,y[:1],v[:1]).shape[-2]; G=2*K; grp=np.concatenate([i[:len(i)//G*G].reshape(-1,G) for i in O]); D={1:[],3:[]}; F={1:[],3:[]}; T=[]; left=[]; ne=[]; W0=np.zeros(len(w))
        A=rows(o,q,(y-C)[grp],v[grp]); N=40
        for _ in range(N):
            W=w.copy(); W[grp]=reduce(A,w[grp],rng); W0+=W/N; left.append((W>0).mean()); ne.append(W.sum()**2/(W**2).sum()/(W>0).sum()); assert W.min()>=0
            for s in D: D[s].append(100*(dep(s,W)/dep(s,w)-1)); F[s].append(100*(dep(s,W*v[:,0])-dep(s,w*v[:,0]))/np.sqrt(dep(s,w)*dep(s,w*v[:,0]**2)))
            t=[]
            for i in O: p=W[i]/W[i].sum(); u=p@v[i]; t.append((p@((v[i]-u)**2)).sum()/3)
            T.append(100*(np.array(t)/T0-1))
        r=lambda z: np.sqrt((np.array(z)**2).mean())
        print(f'{name:28s} K={K:2d} left {np.mean(left):.2f} | density o1 {r(D[1]):.1e} o3 {r(D[3]):.1e} | flux o1 {r(F[1]):.1e} o3 {r(F[3]):.1e} | T cell {r(T):.2f}% mean {np.mean(T):+.3f}% | useful ions {np.mean(ne):.2f} | mean weight err {np.abs(W0/w-1).mean():.2f}')
main()
