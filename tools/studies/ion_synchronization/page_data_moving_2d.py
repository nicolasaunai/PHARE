"""maps of the 2D shock followed by the fine level, for the page: mapsV.py time"""
import json,io,base64,sys,numpy as np,mv2,os
import matplotlib; matplotlib.use('Agg'); from matplotlib.colors import LinearSegmentedColormap; from matplotlib.image import imsave
cm=LinearSegmentedColormap.from_list('t',['#e9f4f8','#8fc3d8','#2f7f9f','#0f4a63','#062430']); t=float(sys.argv[1]); X=(56,122); g=np.arange(*X,.25)+.125; gy=(np.arange(32)+.5)*.25; N='ions_pop_protons_'
def smooth(a,k):
    c=lambda z,p:np.convolve(np.pad(z,k//2,p),np.ones(k)/k,'valid'); return np.apply_along_axis(c,0,np.apply_along_axis(c,1,a,'wrap'),'edge')
def level(r,l,dx):
    n=mv2.lev(r,N+'density',t,l); F=[mv2.lev(r,N+'flux',t,l,c) for c in 'xyz']; M=[mv2.lev(r,N+'momentum_tensor',t,l,c+c) for c in 'xyz']; x=np.array(sorted(n)); ny=round(8/dx)
    a=np.array([np.mean([M[i][k]/n[k]-(F[i][k]/n[k])**2 for i in range(3)],0)[:ny] for k in x]); a=smooth(a,int(round(1.25/dx))//2*2+1); y=np.arange(ny+1)*dx
    b=np.stack([np.interp(g,x,a[:,j]) for j in range(ny)]); b=np.vstack([b,b[:1]]); return np.stack([np.interp(gy,y,b[:,i]) for i in range(len(g))],1)
d=json.load(open('page/data2.json')); d['mv']={'x':X,'m':{}}
for k,r in(('uniform','V_uniform_s1'),('today','N_none_s1'),('new','N_pair_s1'),('shape','N_shape_s1')):
    if not os.path.exists(f'runs/{r}/{N}density.h5'): print('no',r); continue
    u=k=='uniform'; a=level(r,0,.25 if u else .5); iv=[] if u else mv2.fine(r,t)
    if iv:
        b=level(r,1,.25)
        for p,q in iv: m=(g>p)&(g<q); a[:,m]=b[:,m]
    f=io.BytesIO(); imsave(f,np.clip(a[::-1]/10,0,1),cmap=cm,format='png',vmin=0,vmax=1); d['mv']['m'][k]=[base64.b64encode(f.getvalue()).decode(),iv]; print(k,a.shape,iv,a.min().round(2),a.max().round(2))
json.dump(d,open('page/data2.json' if len(sys.argv)<3 else sys.argv[2],'w'),separators=(',',':'))
