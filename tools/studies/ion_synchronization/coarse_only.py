"""is it only the coarse resolution? the 1D Mach 5 shock with fine cells everywhere, coarse cells everywhere, and a fine patch at the shock (today's code).
Ion temperature against position, mean of the last third of the run (t = 20 to 30) and of the seeds, in bins of 1 di; and the mean density and temperature past the border, seed by seed.
coarse_only.py data.json : adds them to the data of the page, as `co`"""
import numpy as np,glob,json,sys
g=np.arange(-40,13); c={'x':[-39.5,1]}
for k,r in(('uniform','uniform'),('coarse','coarse'),('today','none')):
    F=sorted(glob.glob(f'runs/A_{r}_s*/digest.npz')); P=[]; N=[]; T=[]
    for f in F:
        z=np.load(f); x=z['x0']; b=np.digitize(x,g)-1; ok=(b>=0)&(b<len(g)-1); P.append(np.bincount(b[ok],z['T0'][ok],len(g)-1)/np.bincount(b[ok],minlength=len(g)-1)); m=z['t0']>=20; N.append(z['ts_n0_-40_-10'][m].mean()); T.append(z['ts_T0_-40_-10'][m].mean())
    c[k]=np.mean(P,0).round(2).tolist(); c[k+'_n']=[round(float(v),4) for v in N]; c[k+'_T']=[round(float(v),4) for v in T]; print(k,len(F),'n',round(np.mean(N),2),'T',round(np.mean(T),2),'median T',round(np.median(T),2),sorted(c[k+'_T'])); print(c[k])
if len(sys.argv)>1: d=json.load(open(sys.argv[1])); d['co']=c; json.dump(d,open(sys.argv[1],'w'),separators=(',',':'))
