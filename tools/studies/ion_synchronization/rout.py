"""plasma that has left the fine level in the outflow, and the reconnected flux: against the two runs with fine cells everywhere.
rout.py times ref1,ref2 run ...   zone: 10.8 to 16 di from the X line, within 2.4 di of the sheet, squares of 1.6 di; both sheets, both sides folded together for the means"""
import ran,sys,numpy as np,warnings; warnings.filterwarnings('ignore')
def flux(r,t):
    h=ran.shape(r)[2]; b=ran.field(r,'EM_B',t,0,'y'); return [.5*np.nansum(abs(b[:-1,int(round(y/h))]))*h for y in(6.4,19.2)]
def sq(r,t):
    m,_=ran.best(r,t); h=.4 if r.startswith('RU') else ran.shape(r)[2]
    if r.startswith('RU') and ran.shape(r)[2]>.3: h=.8
    n,m0=m['n'],m; X=np.arange(n.shape[0])*h; Y=np.arange(n.shape[1])*h; u=X-25.6; o=[]
    for y in(6.4,19.2):
        for s in(-1,1):
            for a in(10.8,12.4,14.):
                for q in(-2.4,-.8,.8):
                    k=(s*u>=a-1e-6)&(s*u<a+1.6-1e-6); j=(Y-y>=q-1e-6)&(Y-y<q+1.6-1e-6); z=np.ix_(k,j); w=n[z]; av=lambda f:float((w*f[z]).sum()/w.sum()); o.append((w.mean(),av(m['T']),s*av(m['Vx']),av(m['Vz'])))
    return np.array(o)
if __name__=='__main__':
    refs=sys.argv[2].split(','); runs=sys.argv[3:]
    for t in map(float,sys.argv[1].split(',')):
        R=[sq(r,t) for r in refs]; ref=np.mean(R,0); F=[flux(r,t) for r in refs]; d=R[0]-R[1]; e=lambda a:np.sqrt((a**2).mean(0))
        print(f't={t:.0f} two references: flux',np.round(F,2).tolist(),'| rms between them n,T % Vx,Vz',np.round(e(d/ref*[100,100,0,0]+d*[0,0,1,1]),3)[:].tolist(),'mean n,T,Vout',np.round([q.mean(0)[:3] for q in R],3).tolist())
        for r in runs:
            if r in('RG_none_s2','RG_draw_s2') and t>40: continue
            q=sq(r,t); d=q-ref; print(f'   {r:12s} flux',np.round(flux(r,t),2),'rms n,T % Vx,Vz',np.round(e(d/ref*[100,100,0,0]+d*[0,0,1,1]),3),'mean n,T,Vout',np.round(q.mean(0)[:3],3))
