"""slices of the 2D maps for the page: ion temperature averaged over y, same smoothing as the maps, both seeds. Adds d['sl'] to page/data2.json"""
import json,sys,importlib,numpy as np
from concurrent.futures import ProcessPoolExecutor
N='ions_pop_protons_'
def prof(a):
    r,t,kind,g=a
    if kind=='fix':
        import ana2
        def L(l,dx): 
            tt,x,n,T=ana2.ions(r,l); return x,T[-1].mean(1),dx
        uni='uniform' in r; lev=L; fi=lambda:[(-8.,12.)]
    else:
        import mv2
        uni='uniform' in r
        def lev(l,dx):
            n=mv2.lev(r,N+'density',t,l); F=[mv2.lev(r,N+'flux',t,l,c) for c in 'xyz']; M=[mv2.lev(r,N+'momentum_tensor',t,l,c+c) for c in 'xyz']; x=np.array(sorted(n)); ny=round(8/dx)
            return x,np.array([np.mean([M[i][k]/n[k]-(F[i][k]/n[k])**2 for i in range(3)],0)[:ny].mean() for k in x]),dx
        fi=lambda:mv2.fine(r,t)
    def s(l,dx):
        x,p,_=lev(l,dx); k=int(round(1.25/dx))//2*2+1; return np.interp(g,x,np.convolve(np.pad(p,k//2,'edge'),np.ones(k)/k,'valid'))
    o=s(0,.25 if uni else .5)
    if not uni:
        b=s(1,.25)
        for p,q in fi(): m=(g>p)&(g<q); o[m]=b[m]
    return o
SETS={'st2':(None,'fix',(-40,14),{'uniform':'T_uniform','today':'T_none','new':'T_pair','shape':'T_shape'}),
      'mv':(24.,'mv',None,{'uniform':'V_uniform','today':'N_none','new':'N_pair','shape':'N_shape'}),
      'bd':(32.,'mv',(60,146),{'uniform':'Y_uniform','near':'Y_b10','far':'Y_b30'}),
      'ed':(34.,'mv',(60,146),{'uniform':'Y_uniform','all':'Y_b30','edge':'YD_b30'}),
      'io':(26.,'mv',(60,130),{'uniform':'Y_uniform','few':'Y_b10','many':'YP200_b10'})}
if __name__=='__main__':
    import os
    d=json.load(open('page/data2.json')); J=[]
    for s,(t,kind,X,R) in SETS.items():
        X=X or d['mv']['x']; g=np.arange(*X,.5)+.25
        J+=[(s,k,(f'{r}_s{i}',t,kind,g)) for k,r in R.items() for i in(1,2) if os.path.exists(f'runs/{r}_s{i}/{N}density.h5')]
    with ProcessPoolExecutor(4) as p: O=list(p.map(prof,[j[2] for j in J]))
    d['sl']={}
    for (s,k,a),o in zip(J,O): e=d['sl'].setdefault(s,{'x':[float(a[3][0]),.5]}); e.setdefault(k,[]).append([round(float(v),2) for v in o]); print(s,k,a[0],len(o),o.min().round(2),o.max().round(2))
    json.dump(d,open('page/data2.json','w'),separators=(',',':'))
