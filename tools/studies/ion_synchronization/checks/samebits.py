"""samebits.py run0 run1 [t0]: are all the values two runs wrote at their common times the same, bit for bit? patches are matched by their box"""
import h5py,sys,glob,os,numpy as np
a,b=sys.argv[1:3]; n=bad=0; first={}
for f in sorted(glob.glob(f'runs/{a}/*.h5')):
    g=f'runs/{b}/{os.path.basename(f)}'
    if not os.path.exists(g): print('missing',g); continue
    with h5py.File(f) as F,h5py.File(g) as G:
        ts=sorted(set(F['t'])&set(G['t']),key=float)
        for t in ts:
            def L(H): return {(l,tuple(np.round(p.attrs['origin'],6)),tuple(p.attrs['nbrCells']),k):p[k][()] for l,q in H['t'][t].items() for p in q.values() for k in p}
            x,y=L(F),L(G)
            if set(x)!=set(y): bad+=1; first.setdefault(os.path.basename(f),(t,'patches differ')); continue
            for k in x:
                n+=1; same=x[k].shape==y[k].shape and x[k].tobytes()==y[k].tobytes()
                if not same: bad+=1; first.setdefault(os.path.basename(f),(t,k[0],k[3],'shape' if x[k].shape!=y[k].shape else float(np.abs(x[k].astype(float)-y[k]).max())))
print(f'{a} {b}: {n} datasets, times {ts[0]}..{ts[-1]}, different: {bad}',first if bad else '')
