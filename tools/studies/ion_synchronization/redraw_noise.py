import numpy as np, particles as ph
from tabB import vals
rng=np.random.default_rng(1)
def order(v,i):
    n=len(i)
    if n<=2: return list(i)
    k=np.ptp(v[i],axis=0).argmax(); h=2*((n//2+1)//2)
    if h>=n: return list(i)
    i=i[np.argsort(v[i,k])]; return order(v,i[:h])+order(v,i[h:])
def mom(v,w): u=(w[:,None]*v).sum(0)/w.sum(); return [w.sum(),*u,(w[:,None]*(v-u)**2).sum()/w.sum()/3]
for t,c0 in((5,295),(5,310),(5,287)):
    x,v,w,c=ph.ions('PH_none',t,1); k=(c//2)==c0; v,w=v[k],w[k]; n=len(w); o=np.array(order(v,np.arange(n))); M=np.array(mom(v,w)); R={'random':[],'pair':[]}
    a,b=o[0:n//2*2:2],o[1:n//2*2:2]
    for _ in range(4000):
        m=rng.random(n)<.5; R['random'].append(mom(v[m],2*w[m]))
        f=rng.random(len(a))*(w[a]+w[b])<w[a]; j=np.where(f,a,b); W=w[a]+w[b]
        if n%2: j=np.append(j,o[-1]); W=np.append(W,w[o[-1]])
        R['pair'].append(mom(v[j],W))
    print(f'cell x={c0*.5-150} n={n} T={M[4]:.2f} vth={M[4]**.5:.2f}')
    for q,r in R.items():
        r=np.array(r); print(f'  {q:7s} mass {100*r[:,0].std()/M[0]:.2f}%  vx,vy,vz {r[:,1:4].std(0).round(3)}  T {100*r[:,4].std()/M[4]:.2f}%  mean bias T {100*(r[:,4].mean()/M[4]-1):.2f}%')
ref=vals('A','uniform',-28,-10); print('ref',ref.mean(0))
for m in('random','pair'):
    q=vals('A',m,-28,-10); print(m,len(q),'dT,dn,dP % mean',(100*(q[:,:3]/ref[:,:3].mean(0)-1)).mean(0).round(1),'seed std',(100*q[:,:3]/ref[:,:3].mean(0)).std(0,ddof=1).round(2),'mass change %',q[:,3].round(3))
