"""2D moving shock, border 10 or 30 di behind: same slices of plasma for both (left behind by both), t = 28 to 34"""
import mv2,numpy as np
from concurrent.futures import ProcessPoolExecutor
U=['Y_uniform_s1','Y_uniform_s2']; R=U+[f'Y_{m}_s{s}' for m in('b10','b30') for s in(1,2)]; ts=[float(t) for t in range(28,35)]
def job(a): return mv2.cells(a,66.)
if __name__=='__main__':
    J=[(r,t) for r in R for t in ts]
    with ProcessPoolExecutor(4) as p: O=dict(zip(J,p.map(job,J)))
    B=lambda o,a,q:np.mean([o[x][q] for x in o if a<=x<a+4])
    ok=lambda o,a:sum(a<=x<a+4 for x in o)>=6
    print({r:O[r,34.][1] for r in R[2:]})
    for nm,test in(('slices left behind by both',lambda t,a:all(ok(O[r,t][0],a) for r in R)),('slices left behind by b10',lambda t,a:all(ok(O[r,t][0],a) for r in R if 'b30' not in r))):
        S=[(t,a) for t in ts for a in range(66,122,4) if test(t,a)]; print(nm,len(S),'x up to',max(a for _,a in S)+4)
        for r in R:
            if 'b30' in r and 'both' not in nm: continue
            out=[]
            for q,n in((0,'T'),(3,'n'),(4,'Bz'),(5,'Vx')):
                e=np.array([100*(B(O[r,t][0],a,q)/(B(O[U[1]][0] if 0 else O[U[1],t][0],a,q) if r==U[0] else B(O[U[0],t][0],a,q) if r==U[1] else np.mean([B(O[u,t][0],a,q) for u in U]))-1) for t,a in S]); out.append(f'{n}: typical {abs(e).mean():4.1f} mean {e.mean():+4.1f}')
            print(f'  {r:13s}',' | '.join(out))
    print('shock position minus 60+2t')
    for r in R: 
        o=[]
        for t in(10.,20.,28.,34.):
            b=mv2.lev(r,'EM_B',t,0 if 'uniform' in r else 1,'z'); o.append(round(max(x for x in b if 50<x<200 and b[x].mean()>1.8)-60-2*t,2))
        print('  ',r,o)
