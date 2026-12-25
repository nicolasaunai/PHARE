"""velocity distributions of the hidden and fine ions at the same place, in the same run.
wrong = share of the ions that would have to change velocity bin to turn one distribution into the other (half the sum of |f0-f1|, bins of .35 in two directions);
noise = the same after shuffling the two sets together: what two samples of one distribution would give"""
import ran,numpy as np,sys
def tv(a,wa,b,wb,h=.35,lim=3.5):
    e=np.arange(-lim,lim+h/2,h); H=lambda v,w:np.histogram2d(np.clip(v[:,0],-lim+.01,lim-.01),np.clip(v[:,1],-lim+.01,lim-.01),bins=[e,e],weights=w)[0]/w.sum(); return .5*np.abs(H(a,wa)-H(b,wb)).sum()
def compare(v0,w0,v1,w1,rng):
    n0=len(v0); v=np.r_[v0,v1]; w=np.r_[w0/w0.sum(),w1/w1.sum()*1.]; out={}
    for nm,c in(('xy',[0,1]),('xz',[0,2])):
        s=tv(v0[:,c],w0,v1[:,c],w1); z=[]
        for _ in range(20):
            p=rng.permutation(len(v)); a,b=p[:n0],p[n0:]; z.append(tv(v[a][:,c],w[a],v[b][:,c],w[b]))
        out[nm]=(100*s,100*np.mean(z))
    return out
def border(r,t,d=1.6,hy=2.,xc=25.6,bx=10.,ys=(6.4,19.2)):
    """the ions about to leave the fine box with the outflow: within d of its left and right borders, within hy of the sheet"""
    A=[ran.ions(r,t,l) for l in(0,1)]; o=[]; rng=np.random.default_rng(1)
    for y in ys:
        for s in(-1,1):
            q=[]
            for x,v,w in A:
                u=s*(x[:,0]-xc); m=(u>bx-d)&(u<bx)&(abs(x[:,1]-y)<hy); q+=[v[m]*[s,1,1],w[m]]
            c=compare(*q,rng); mo=lambda v,w:[np.average(v[:,i],weights=w) for i in range(3)]+[sum(np.average(v[:,i]**2,weights=w)-np.average(v[:,i],weights=w)**2 for i in range(3))/3]
            o.append((len(q[0]),len(q[2]),c,mo(q[0],q[1]),mo(q[2],q[3]),q[1].sum()/q[3].sum()))
    return o
if __name__=='__main__':
    for r in sys.argv[2:]:
        for t in map(float,sys.argv[1].split(',')):
            for i,(a,b,c,m0,m1,m) in enumerate(border(r,t)): print(r,t,'sheet',i//2,'LR'[i%2],a,b,'wrong/noise %',{k:tuple(round(z,1) for z in v) for k,v in c.items()},'Vout,Vy,Vz,T hidden',np.round(m0,2),'fine',np.round(m1,2),'mass',round(m,2))
