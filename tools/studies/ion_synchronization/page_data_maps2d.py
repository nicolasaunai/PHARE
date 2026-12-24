import json,io,base64,numpy as np,ana2
import matplotlib; matplotlib.use('Agg'); from matplotlib.colors import LinearSegmentedColormap; from matplotlib.image import imsave
cm=LinearSegmentedColormap.from_list('t',['#e9f4f8','#8fc3d8','#2f7f9f','#0f4a63','#062430'])
d=json.load(open('page/data2.json')); g=np.arange(-40,14,.25)+.125; gy=(np.arange(32)+.5)*.25; box=lambda a,k:np.apply_along_axis(lambda z:np.convolve(np.pad(z,k//2,'edge'),np.ones(k)/k,'valid'),0,np.apply_along_axis(lambda z:np.convolve(np.r_[z[-(k//2):],z,z[:k//2]],np.ones(k)/k,'valid'),1,a))
def grid(name,l,dx):
    t,x,n,T=ana2.ions(name,l); a=box(T[-1],int(round(1.25/dx))//2*2+1); y=np.arange(a.shape[1])*dx; b=np.stack([np.interp(g,x,a[:,j]) for j in range(a.shape[1])]); b=np.vstack([b,b[:1]]); return np.stack([np.interp(gy,np.r_[y,8.],b[:,i]) for i in range(len(g))],1),t[-1]
d['st2']={}
for k,r in(('uniform','T_uniform_s1'),('today','T_none_s1'),('new','T_pair_s1'),('shape','T_shape_s1')):
    a,t=grid(r,0,.25 if k=='uniform' else .5)
    if k!='uniform': b,_=grid(r,1,.25); m=(g>-8)&(g<12); a[:,m]=b[:,m]
    print(k,t,a.shape,'mean T -28..-10',a[:,(g>-28)&(g<-10)].mean().round(2),'min/max',a.min().round(2),a.max().round(2))
    f=io.BytesIO(); imsave(f,np.clip(a[::-1]/10,0,1),cmap=cm,format='png',vmin=0,vmax=1); d['st2'][k]=base64.b64encode(f.getvalue()).decode()
json.dump(d,open('page/data2.json','w'),separators=(',',':'))
