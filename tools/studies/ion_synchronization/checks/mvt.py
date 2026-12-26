import mv2,numpy as np,sys
from concurrent.futures import ProcessPoolExecutor
R=sys.argv[1:]; ts=[15.,18.,21.,25.]
with ProcessPoolExecutor(2) as p: O=dict(zip([(r,t) for r in R for t in ts],p.map(mv2.cells,[(r,t) for r in R for t in ts])))
for t in ts:
    for r in R:
        c,f=O[r,t]; x=sorted(c); a=np.array([c[k] for k in x]); print(t,f'{r:14s}',f'{len(x)} x' ,'T %.3f n %.3f Bz %.3f'%tuple(a[:,[0,3,4]].mean(0)) if len(x) else '-','fine level',[tuple(round(float(v),1) for v in q) for q in f][:4])
