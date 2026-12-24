import json,io,base64,numpy as np,ana,sys
import matplotlib; matplotlib.use('Agg'); from matplotlib.colors import LinearSegmentedColormap; from matplotlib.image import imsave
cm=LinearSegmentedColormap.from_list('t',['#e9f4f8','#8fc3d8','#2f7f9f','#0f4a63','#062430'])
d=json.load(open('page/data2.json'))
for n,r in(('uniform','LONG_uniform_s1'),('today','LONG_none_s1'),('new','LONG_pair_s1')):
    q=ana.ions(r); t=q['t']; x0=ana.params(r)['x0']; X=q['x']-x0; a=q['T']; g=np.arange(-60,15,.5)+.25
    dg=np.load(f'runs/{r}/digest.npz'); k=(X>=-28)&(X<=-10); print(n,a.shape,'diff with curve:',np.abs(a[:,k].mean(1)-dg['ts_T0_-28_-10']).max(),'upstream T',a[:,(X>5)&(X<12)][:40].mean().round(3))
    a=np.stack([np.interp(g,X,np.convolve(z,np.ones(3)/3,'same')) for z in a]);
    if n!='uniform':
        f1=ana.ions(r,1); X1=f1['x']-x0; print('  fine level',X1[[0,-1]],len(f1['t'])==len(t)); m=(g>-8)&(g<12)
        a[:,m]=np.stack([np.interp(g[m],X1,np.convolve(np.pad(z,2,'edge'),np.ones(5)/5,'valid')) for z in f1['T']])
        print('  T outside/inside border at t=20,40,60,80:',a[20:,(g>-14)&(g<-8)].mean(1)[::20].round(2),a[20:,(g>-8)&(g<-3)].mean(1)[::20].round(2))
    print('  t=0 behind',a[0,g<-20].mean().round(2)); print(np.percentile(a,[50,95,99,100]).round(1),t[0],t[-1])
    f=io.BytesIO(); imsave(f,np.clip(a[::-1]/10,0,1),cmap=cm,format='png',vmin=0,vmax=1); d['st'][n]=base64.b64encode(f.getvalue()).decode()
json.dump(d,open('page/data2.json','w'),separators=(',',':'))
