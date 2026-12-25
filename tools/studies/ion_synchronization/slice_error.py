"""slices T(x) of the 2D runs against the two all-fine runs, by region and time: rms and mean difference in %, noise = half difference of the two all-fine runs scaled to a single run against the mean"""
import numpy as np,page_data_slices as slices
from concurrent.futures import ProcessPoolExecutor
ts=[20.,22.,24.,26.,28.,30.,32.,34.]; g=np.arange(60,146,.5)+.25; R=[f'Y_{k}_s{i}' for k in('uniform','b10','b30') for i in(1,2)]
if __name__=='__main__':
    J=[(r,t,'mv',g) for r in R for t in ts]
    with ProcessPoolExecutor(4) as p: O={(j[0],j[1]):o for j,o in zip(J,p.map(slices.prof,J))}
    np.save('slerr.npy',O,allow_pickle=True)
    u={t:(O[R[0],t]+O[R[1],t])/2 for t in ts}
    # regions follow the shock (60+2t-2)
    for nm,lo,hi in(('66 to border30',66,lambda s:s-34),('34 to 14 behind (in b30 fine level)',lambda s:s-34,lambda s:s-14),('14 to 4 behind (fine in both)',lambda s:s-14,lambda s:s-4)):
        print(nm)
        for r in R:
            o=[]
            for t in ts:
                s=58+2*t; a=lo if isinstance(lo,int) else lo(s); m=(g>max(a,66))&(g<hi(s))
                if m.sum()<12: o.append('   .    '); continue
                e=O[r,t][m]/u[t][m]-1; f=np.sqrt(3) if 'uniform' in r else 1 # run against an independent mean of two
                o.append(f'{100*f*np.sqrt((e**2).mean()):4.1f}{100*e.mean():+4.0f}')
            print(f'  {r:13s}',' '.join(o))
    print('bump amplitude: std of T(x)/mean, 34 to 4 behind'); 
    for r in R: print(f'  {r:13s}',' '.join(f'{100*O[r,t][m].std()/O[r,t][m].mean():5.1f}' for t in ts for m in[(g>max(66,58+2*t-34))&(g<58+2*t-4)]))
    print('fixed plasma 66-90'); 
    for r in R: print(f'  {r:13s}',' '.join(f'{100*O[r,t][m].std()/O[r,t][m].mean():5.1f}' for t in ts for m in[(g>66)&(g<90)]))
