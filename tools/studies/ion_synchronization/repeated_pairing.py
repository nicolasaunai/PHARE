import numpy as np, particles as ph
from redraw_noise import order, mom
rng=np.random.default_rng(1)
def pair(v,w):
    n=len(w); o=np.array(order(v,np.arange(n))); a,b=o[0:n//2*2:2],o[1:n//2*2:2]; W=w[a]+w[b]; j=np.where(rng.random(len(a))*W<w[a],a,b)
    if n%2: j=np.append(j,o[-1]); W=np.append(W,w[o[-1]])
    return v[j],W
x,v,w,c=ph.ions('PH_none',5,1); k=(c//2)==295; v,w=v[k],w[k]; M=np.array(mom(v,w))
for r in(1,2,3):
    R=[]
    for _ in range(300):
        q=(v,w)
        for _ in range(r): q=pair(*q)
        R.append(mom(*q))
    R=np.array(R); print(f'keep 1 in {2**r}: ions {len(q[1])} mass {100*R[:,0].std()/M[0]:.3f}% vx {100*R[:,1].std()/M[4]**.5:.2f}% T {100*R[:,4].std()/M[4]:.2f}% bias T {100*(R[:,4].mean()/M[4]-1):.2f}%')
