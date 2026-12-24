import ana, numpy as np
from concurrent.futures import ProcessPoolExecutor
def one(a):
    m,s=a; n=f"S_rest_{m}_s{s}"; t,x,N=ana.load(n,'n'); F=[ana.load(n,'F',c)[2] for c in 'xyz']; M=[ana.load(n,'M',c+c)[2] for c in 'xyz']; dx=x[1]-x[0]
    o=(x<45)|(x>155); l=t>=40
    T=lambda sel,k:np.mean([(M[i][k][:,sel].mean()-0)/N[k][:,sel].mean() for i in range(3)])
    e=[T(o,(t>=a)&(t<a+5)) for a in (0,20,40,55)]
    if m!='uniform':
        t1,x1,N1=ana.load(n,'n',None,1); M1=[ana.load(n,'M',c+c,1)[2] for c in 'xyz']; f=np.mean([q[l].mean()/N1[l].mean() for q in M1])
    else: f=np.nan
    N0=N[:,:-1].sum(1); px=[f[:,:-1].sum(1)[-1]/N0[-1] for f in F]
    return m,s,e,f,100*(N0[-1]/N0[0]-1),px
with ProcessPoolExecutor(2) as ex:
    for r in ex.map(one,[(m,s) for m in('uniform','none','random','pair','cell','exact') for s in(1,2)]): print(r[0],r[1],'T outside level t~2,22,42,57:',np.round(r[2],4),'fine',round(float(r[3]),4),'dM%% %.3f'%r[4],'u',np.round(r[5],4))
