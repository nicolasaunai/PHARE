import numpy as np, json, base64, io, os, particles as ph, tabS
from data import dev
import matplotlib; matplotlib.use('Agg'); from matplotlib.colors import LinearSegmentedColormap; from matplotlib.image import imsave
rng=np.random.default_rng(3); b64=lambda a:base64.b64encode(np.asarray(a).tobytes()).decode()
D=lambda n:np.load(f"runs/{n}/digest.npz"); out=json.load(open('page/data.json'))
# phase space, x in [-30,13], vx in [-9,9], one byte each
def pts(run,t,l,n):
    x,v,w,_=ph.ions(run,t,l); lo=-8 if l else -30; m=(x>lo)&(x<13)&(abs(v[:,0])<9); x,v,w=x[m],v[m,0],w[m]
    k=rng.choice(len(x),n,p=w/w.sum()); return b64(np.stack([np.round((x[k]+30)/43*255),np.round((v[k]+9)/18*255)],1).astype('u1'))
T=[0,1,2,3,5,8,12,16,20,25,30]
out['ph']=dict(t=T,fine=[pts('PH_none',t,1,1700) for t in T],today=[pts('PH_none',t,0,2800) for t in T],new=[pts('PH_pair',t,0,2800) for t in T])
# spread of vx of the ions in the last 6 di of the covered region
def tx(run,t,l):
    x,v,w,_=ph.ions(run,t,l); m=(x>-8)&(x<-4); w=w[m]/w[m].sum(); return [float((w*(v[m,i]-(w*v[m,i]).sum())**2).sum()) for i in range(3)]
out['ph']['T']={k:[round(sum(tx(r,t,l))/3,2) for t in T] for k,r,l in(('fine','PH_none',1),('today','PH_none',0),('new','PH_pair',0))}; print(out['ph']['T'])
# one coarse cell of real fine ions
x,v,w,c=ph.ions('PH_none',5,1); k=(c//2)==295; print('cell',k.sum(),x[k].min(),x[k].max(),w[k].min(),w[k].max())
o=rng.permutation(np.where(k)[0]); out['cell']=dict(v=np.round(v[o]*100).astype(int).ravel().tolist(),x=np.round((x[o]-x[k].min())/.5*100).astype(int).tolist(),n=int(k.sum()))
# space-time temperature
cm=LinearSegmentedColormap.from_list('t',['#e9f4f8','#8fc3d8','#2f7f9f','#0f4a63','#062430'])
for n,r in(('uniform','LONG_uniform_s1'),('today','LONG_none_s1'),('new','LONG_pair_s1')):
    d=D(r); X=d['xt']; m=(X>-60)&(X<15); a=d['Tpt'][:,m]; g=np.arange(-60,15,.5); a=np.stack([np.interp(g,X[m],np.convolve(q,np.ones(3)/3,'same')) for q in a]); f=io.BytesIO(); imsave(f,np.clip(a[::-1]/10,0,1),cmap=cm,format='png'); out.setdefault('st',{})[n]=base64.b64encode(f.getvalue()).decode(); print(n,a.shape,len(f.getvalue()),np.percentile(a,[50,95,99]))
# gap between hidden and fine ions in steepening waves
out['wave']={}
for A in('0.05','0.15','0.3','0.5'):
    g=[]
    for s in(1,2):
        t,xx,q=tabS.get(f'S_fast{A}_none_s{s}'); _,x1,q1=tabS.get(f'S_fast{A}_none_s{s}',1); b=tabS.binned(xx,q['T'])[:,10:30]; kk=(x1/5).astype(int); f=np.stack([q1['T'][:,(kk==i)&(x1<150)].mean(1) for i in range(10,30)],1); g.append(100*np.sqrt(((b-f)**2).mean(1))/f.mean(1))
    out['wave'][A]=np.convolve(np.pad(np.mean(g,0),2,'edge'),np.ones(5)/5,'valid')[::2].round(1).tolist()
# error grid
R=[('1.6',{8:'M1.6',32:'WM1.6'}),('2',{8:'M2',32:'WM2'}),('2.5',{8:'M2.5',32:'WM2.5'}),('3',{2:'D2M3',4:'D4M3',8:'M3',16:'LD16M3',32:'LD32M3'}),('4',{8:'M4'}),('5',{2:'D2',4:'D4',8:'A',16:'LD16',32:'LD32'}),('6.5',{8:'M6.5'}),('8',{8:'M8'})]
out['grid']=[dict(m=m,c={str(d):[round(float(np.abs(dev(t,k)).mean(0).max()),1) for k in('none','exact')] for d,t in q.items()}) for m,q in R]
json.dump(out,open('page/data2.json','w'),separators=(',',':')); print(os.path.getsize('page/data2.json'))
