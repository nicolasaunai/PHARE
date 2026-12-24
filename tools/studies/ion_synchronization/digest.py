"""one digest.npz per finished shock run: profiles averaged over t in [20,30] (or last third) and time series"""
import glob, os, sys, numpy as np, ana
from concurrent.futures import ProcessPoolExecutor
def one(name):
    out=f"runs/{name}/digest.npz"
    if os.path.exists(out): return
    try:
        P=ana.params(name); d={}
        if 'failed' in P or not P.get('tend'): return
        two=P['level'] in ('fine','tagging')
        for l in ((0,1) if two and P['level']=='fine' else (0,)):
            q=ana.ions(name,l); t=q['t']; m=t>=P['tend']*2/3-1e-6
            Mx=ana.flux(name,l); n=q['n']
            d[f'x{l}']=q['x']-P['x0']; d[f't{l}']=t
            nm=n[m].mean(0); V=[f*n for f in q['V']]
            d[f'n{l}']=nm; d[f'Tp{l}']=q['Tp'][m].mean(0); d[f'Tzz{l}']=q['Tzz'][m].mean(0); d[f'T{l}']=q['T'][m].mean(0)
            d[f'V{l}']=q['V'][0][m].mean(0); d[f'P{l}']=Mx[m].mean(0)
            X=d[f'x{l}']
            for a,b in ((-7,-2),(-9,-2),(-18,-10),(-28,-10),(-40,-10)):
                s=(X>=a)&(X<=b)
                if s.any(): d[f'ts_T{l}_{a}_{b}']=q['T'][:,s].mean(1); d[f'ts_Tp{l}_{a}_{b}']=q['Tp'][:,s].mean(1); d[f'ts_n{l}_{a}_{b}']=n[:,s].mean(1)
            if l==0:
                d['mass']=n[:,:-1].sum(1); 
                d['front']=np.array([X[np.where((k>1+.4*(P['r']-1))&(X<110))[0].max()] if ((k>1+.4*(P['r']-1))&(X<110)).any() else np.nan for k in n]) if 'r' in P else 0
                keep=(X>-90)&(X<110); d['xt']=X[keep]; d['nt']=n[:,keep].astype('f4'); d['Tpt']=q['Tp'][:,keep].astype('f4')
        np.savez(out,**d); ana.load.cache_clear()
    except Exception as e: return f"{name}: {e!r}"[:200]
if __name__=='__main__':
    os.nice(5)
    N=[f.split('/')[1] for f in glob.glob('runs/*/params.json') if not f.split('/')[1].startswith(('S_','fr_'))]
    with ProcessPoolExecutor(2) as ex:
        for r in ex.map(one,N):
            if r: print(r)
    print(len(glob.glob('runs/*/digest.npz')))
