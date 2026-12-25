"""2D, moving level: temperature bumps behind the shock against the number of ions, t = 18 to 26. ionc.py group ..."""
import numpy as np,slices,sys,os
from concurrent.futures import ProcessPoolExecutor
ts=[float(t) for t in os.environ.get('TS','18,19,20,21,22,23,24,25,26').split(',')]; g=np.arange(60,146,.5)+.25; G=sys.argv[1:]; R=[f'{k}_s{i}' for k in G for i in(1,2)]; R=[r for r in R if os.path.exists(f'runs/{r}/params.json')]
if __name__=='__main__':
    J=[(r,t,'mv',g) for r in R for t in ts]
    with ProcessPoolExecutor(3) as p: O={(j[0],j[1]):o for j,o in zip(J,p.map(slices.prof,J))}
    u={t:(O['Y_uniform_s1',t]+O['Y_uniform_s2',t])/2 for t in ts}
    for lo,hi in((34,4),(34,14),(14,4)):
        print(f'{lo} to {hi} di behind the shock: bump amplitude %, amplitude over the reference, rms error %, mean error %')
        for r in R:
            a=[];e=[];b=[];q=[]
            for t in ts:
                s=58+2*t; m=(g>max(66,s-lo))&(g<s-hi)
                if m.sum()<12: continue
                T=O[r,t][m];U=u[t][m]; a.append(T.std()/T.mean()); d=T/U-1; f=3**.5 if 'Y_uniform' in r else 1; e.append(f*d.std()); b.append(d.mean()); q.append(np.polyfit(U/U.mean()-1,T/T.mean()-1,1)[0])
            print(f'  {r:16s} {100*np.mean(a):5.1f}  {np.mean(q):5.2f}  {100*np.mean(e):5.1f} {100*np.mean(b):+5.1f}')
