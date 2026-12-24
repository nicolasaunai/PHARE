"""size of the local error in the plasma left behind: bins of 4 di, |run/reference - 1| averaged over bins and dumps.
The reference is the mean of the two runs with fine cells everywhere; for these, one against the other."""
import mv2,numpy as np,json
from concurrent.futures import ProcessPoolExecutor
U=['V_uniform_s1','V_uniform_s2']; R=U+[f'N_{m}_s{s}' for m in('none','pair','pairev10','shape') for s in(1,2)]; ts=[float(t) for t in range(20,26)]
if __name__=='__main__':
    J=[(r,t) for r in R for t in ts]
    with ProcessPoolExecutor(4) as p: O=dict(zip(J,p.map(mv2.cells,J)))
    B=lambda o,a,q:np.mean([o[x][q] for x in o if a<=x<a+4])
    left={t:[a for a in range(66,98,4) if sum(a<=x<a+4 for x in O['N_none_s1',t][0])>=6 and sum(a<=x<a+4 for x in O[U[0],t][0])>=6] for t in ts}; print(left)
    for r in R:
        out=[]
        for q,n in((0,'T'),(3,'n'),(4,'Bz'),(5,'Vx')):
            e=[]
            for t in ts:
                for a in left[t]:
                    ref=B(O[U[1],t][0],a,q) if r==U[0] else B(O[U[0],t][0],a,q) if r==U[1] else (B(O[U[0],t][0],a,q)+B(O[U[1],t][0],a,q))/2
                    e.append(100*(B(O[r,t][0],a,q)/ref-1))
            e=np.array(e); out.append(f'{n}: typical {abs(e).mean():5.1f} range {e.min():+6.1f} {e.max():+6.1f}')
        print(f'{r:14s}',' | '.join(out))
    from collections import defaultdict
    print('shock position (Bz>1.8, finest level) minus 60+2t'); 
    for r in R:
        o=[]
        for t in(8.,16.,20.,25.):
            b=mv2.lev(r,'EM_B',t,0 if 'uniform' in r else 1,'z'); o.append(round(max(x for x in b if 50<x<150 and b[x].mean()>1.8)-60-2*t,2))
        print(r,o)
