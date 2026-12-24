import numpy as np, sympy as sp, particles as ph
# the coarse shape is a sum of fine shapes at the same centre (two-scale relation), orders 1,2,3
def B(o,x): a=np.abs(x); return {1:np.where(a<1,1-a,0),2:np.where(a<.5,.75-a*a,np.where(a<1.5,.5*(1.5-a)**2,0)),3:np.where(a<1,2/3-a*a+a**3/2,np.where(a<2,(2-a)**3/6,0))}[o]
g=np.linspace(-3,3,4001)
for o in(1,2,3): print('order',o,'two-scale residual',np.abs(B(o,g)-sum(float(sp.binomial(o+1,k))/2**o*B(o,2*g-(k-(o+1)/2)) for k in range(o+2))).max())
rng=np.random.default_rng(1)
def order(v,i):
    n=len(i)
    if n<=2: return list(i)
    k=np.ptp(v[i],axis=0).argmax(); h=2*((n//2+1)//2)
    if h>=n: return list(i)
    i=i[np.argsort(v[i,k])]; return order(v,i[:h])+order(v,i[h:])
x,v,w,c=ph.ions('PH_none',12,1); y=(x+150)/.5; C=np.floor(y).astype(int); cells=np.unique(C); lo=cells[0]+3; nodes=np.arange(lo,cells[-1]-2)
def dep(o,y,w): return np.array([(B(o,n-y)*w).sum() for n in nodes])
def pairs(alpha):
    a,b,s=[],[],[]
    for k in cells:
        i=np.where(C==k)[0]; q=np.column_stack([v[i]]+([alpha*(y[i]-k)*v[i].std(0).max()*3.46] if alpha else [])); O=i[order(q,np.arange(len(i)))]; m=len(O)//2*2; a+=list(O[0:m:2]); b+=list(O[1:m:2]); s+=list(O[m:])
    return map(np.array,(a,b,s))
def study(name,alpha,cm):
    a,b,s=pairs(alpha); s=s.astype(int); W=w[a]+w[b]; D={o:[] for o in(1,2,3)}; F={o:[] for o in(1,2,3)}; V=[]
    for _ in range(150):
        f=rng.random(len(a))*W<w[a]; j=np.where(f,a,b); yy=(w[a]*y[a]+w[b]*y[b])/W if cm else y[j]
        yy=np.append(yy,y[s]); ww=np.append(W,w[s]); vv=np.append(v[j,0],v[s,0]); u=yy-np.floor(yy); V.append((ww*(u-.5)**2).sum()/ww.sum())
        for o in D: D[o].append(dep(o,yy,ww)); F[o].append(dep(o,yy,ww*vv))
    r=f'{name:34s}'
    for o in D:
        t=dep(o,y,w); e=100*(np.array(D[o])/t-1); tf=dep(o,y,w*v[:,0]); vs=np.sqrt(dep(o,y,w*v[:,0]**2)/t); ef=100*(np.array(F[o])-tf)/(t*vs)
        r+=f' | o{o} n noise {e.std(0).mean():.2f} bias {np.abs(e.mean(0)).mean():.2f}; flux noise {ef.std(0).mean():.2f} bias {np.abs(ef.mean(0)).mean():.2f}'
    print(r,f'| x-spread {np.mean(V)/((w*(y-np.floor(y)-.5)**2).sum()/w.sum()):.3f}')
study('pair, own position',0,0); study('pair, centre of the two',0,1); study('pair close in x and v, own pos.',1,0); study('pair close in x and v, centre',1,1); study('  same, x weight 0.3, own',.3,0)
j=[]; R={o:[] for o in(1,2,3)}
for _ in range(150):
    m=rng.random(len(w))<.5
    for o in R: R[o].append(100*(dep(o,y[m],2*w[m])/dep(o,y,w)-1))
print('random n noise',{o:round(np.array(r).std(0).mean(),2) for o,r in R.items()})
