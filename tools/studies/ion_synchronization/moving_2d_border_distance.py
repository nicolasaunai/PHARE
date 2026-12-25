"""2D moving shock with the final redraw: border 10 against 30 di behind, each on what it left behind at the same distance from the shock"""
import mv2,numpy as np
from concurrent.futures import ProcessPoolExecutor
U=['Y_uniform_s1','Y_uniform_s2']; G={'YD_b10':1,'YD_b30':1,'Y_b10':1,'Y_b30':1}; R=U+[f'{g}_s{s}' for g in G for s in(1,2)]; ts=[float(t) for t in range(28,35)]
def job(a): return mv2.cells(a,66.)
if __name__=='__main__':
    J=[(r,t) for r in R for t in ts]
    with ProcessPoolExecutor(2) as p: O=dict(zip(J,p.map(job,J)))
    B=lambda o,a,q:np.mean([o[x][q] for x in o if a<=x<a+4]); ok=lambda o,a:sum(a<=x<a+4 for x in o)>=6
    S=[(t,a) for t in ts for a in range(66,122,4) if all(ok(O[r,t][0],a) for r in R)]; print(len(S),'slices common to all')
    for r in R[2:]:
        e={n:np.array([100*(B(O[r,t][0],a,q)/np.mean([B(O[u,t][0],a,q) for u in U])-1) for t,a in S]) for q,n in((0,'T'),(3,'n'))}
        print(r,' '.join(f'{n} typical {abs(v).mean():.1f} mean {v.mean():+.1f}' for n,v in e.items()))
