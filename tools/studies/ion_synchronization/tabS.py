import ana, numpy as np, os, sys
from concurrent.futures import ProcessPoolExecutor
def binned(x,a,w=5.,L=200.):
    k=(x/w).astype(int); K=int(L/w); k=np.where(k==K,0,k); return np.stack([a[:,k==i].mean(1) for i in range(K)],1)
def get(n,l=0):
    P=ana.params(n); q=ana.ions(n,l) if P['prob']!='beam' else None
    if q is None:
        t,x,a=ana.load(n,'n',None,l); F=ana.load(n,'F','x',l)[2]; M=ana.load(n,'M','xx',l)[2]; T=M/a-(F/a)**2
        return t,x,{'n':a,'T':T}
    return q['t'],q['x'],{'n':q['n'],'T':q['T']}
def one(a):
    pre,m,s=a; n=f"{pre}_{m}_s{s}"
    try:
        t,x,q=get(n); out={}; 
        t1,x1,q1=get(n,1); u=get(f"{pre}_uniform_s{s}"); c=slice(10,30)
        late=t>=t[-1]*.5
        for k in 'nT':
            b=binned(x,q[k]); f=np.full_like(b,np.nan); 
            kk=(x1/5.).astype(int); 
            for i in range(10,30): f[:,i]=q1[k][:,(kk==i)&(x1<150)].mean(1)
            ub=binned(u[1],u[2][k]); sc=ub.mean()
            out['hid_'+k]=100*np.sqrt(((b-f)[late][:,c]**2).mean())/sc
            out['fin_'+k]=100*np.sqrt(((f-ub)[late][:,c]**2).mean())/sc
            o=np.r_[0:10,30:40]; out['out_'+k]=100*np.sqrt(((b-ub)[late][:,o]**2).mean())/sc
            out['bias_'+k]=100*((b-ub)[late][:,o].mean())/sc
        return a,out
    except Exception as e: return a,repr(e)[:80]
if __name__=='__main__':
    pres=['S_rest','S_drift','S_ent4','S_ent2','S_ent1','S_alf0.1','S_alf0.5','S_alfshort','S_fast0.05','S_fast0.15','S_fast0.3','S_fast0.5','S_fast0.8','S_beam2','S_beam5','S_beam8']
    J=[(p,m,s) for p in pres for m in('none','exact') for s in(1,2)]
    with ProcessPoolExecutor(4) as ex: R=dict(ex.map(one,J))
    ks=('hid_n','hid_T','fin_n','fin_T','out_n','out_T','bias_n','bias_T'); print(f"{'':20s}"+' '.join(f"{k:>12s}" for k in ks))
    for p in pres:
        for m in('none','exact'):
            r=[R[p,m,s] for s in(1,2)]
            print(f"{p+' '+m:20s}"+(' '.join(f"{r[0][k]:5.2f} {r[1][k]:5.2f} " for k in ks) if all(isinstance(z,dict) for z in r) else str(r)))
