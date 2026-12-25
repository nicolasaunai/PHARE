"""all the data of the page, from the final redraw (draw, along the border): run allq2.py A first. Writes p3/data.json"""
import json,base64,io,os,numpy as np,ana,mv2,page_data_slices as slices,mapsY_lib as my,particles as ph
import matplotlib; matplotlib.use('Agg'); from matplotlib.colors import LinearSegmentedColormap; from matplotlib.image import imsave
from data import dev
cm=LinearSegmentedColormap.from_list('t',['#e9f4f8','#8fc3d8','#2f7f9f','#0f4a63','#062430'])
png=lambda a:(lambda f:(imsave(f,np.clip(a[::-1]/10,0,1),cmap=cm,format='png',vmin=0,vmax=1),base64.b64encode(f.getvalue()).decode())[1])(io.BytesIO())
old=json.load(open('page/data2.json')); d={k:old[k] for k in('ph','cell')}; d['st']={k:old['st'][k] for k in('uniform','today')}
# ions in the (x,vx) plane
rng=np.random.default_rng(3)
def pts(run,t,l,n):
    x,v,w,_=ph.ions(run,t,l); m=(x>-30)&(x<13)&(abs(v[:,0])<9); x,v,w=x[m],v[m,0],w[m]; k=rng.choice(len(x),n,p=w/w.sum()); return base64.b64encode(np.stack([np.round((x[k]+30)/43*255),np.round((v[k]+9)/18*255)],1).astype('u1').tobytes()).decode()
d['ph'].pop('T',None); d['ph']['new']=[pts('PH_draw',t,0,2800) for t in d['ph']['t']]
# temperature behind the border
g=np.load('runs/LONG_draw_s1/digest.npz'); v=g['ts_T0_-28_-10']; s=np.convolve(np.pad(v,(2,2),'edge'),np.ones(5)/5,'valid')[::2].round(2).tolist(); d['ser']={**{k:old['ser'][k] for k in('t','ref','t1','t2')},'new':s}
for r in('LONG_none_s1','LONG_none_s2','LONG_draw_s1','LONG_draw_s2'):
    z=np.load(f'runs/{r}/digest.npz')['ts_T0_-28_-10']; u=np.mean([np.load(f'runs/LONG_uniform_s{i}/digest.npz')['ts_T0_-28_-10'] for i in(1,2)],0); n=min(len(z),len(u)); q=100*(z[:n]/u[:n]-1); print(r,'T error, thirds of the run',[round(float(q[a:b].mean()),1) for a,b in((n//3,2*n//3),(2*n//3,n))],'range',q[n//4:].min().round(),q[n//4:].max().round())
# error grid
G=[('1.6',{8:'M1.6',32:'WM1.6'}),('2',{8:'M2',32:'WM2'}),('2.5',{8:'M2.5',32:'WM2.5'}),('3',{2:'D2M3',4:'D4M3',8:'M3',16:'LD16M3',32:'LD32M3'}),('4',{8:'M4'}),('5',{2:'D2',4:'D4',8:'A',16:'LD16',32:'LD32'}),('6.5',{8:'M6.5'}),('8',{8:'M8'})]
d['grid']=[dict(m=m,c={str(b):[round(float(np.abs(dev(t,k)).mean(0).max()),1) for k in('none','draw')] for b,t in q.items()}) for m,q in G]
for q in d['grid']: print(q)
for t in('Ti0.05','Ti1.0','Ti3.0','WTi3','TH75','TH60','TH45','O2'): print(t,[round(float(np.abs(dev(t,k)).mean(0).max()),1) for k in('none','draw')])
# every quantity
q=json.load(open('allq_A.json')); r=q['ref']; d['q']={}
for m,k in(('none','none'),('draw','new')):
    z=[v for n,v in q['R'].items() if f'_{m}_' in n]; e=lambda f:float(np.mean([100*(f(v)/f(r)-1) for v in z])); h=lambda k:(lambda v:v[k])
    d['q'][k]=[round(e(h('n'))),round(e(h('Bz'))),round(e(h('Vx'))),round(100*float(np.mean([v['Vy']-r['Vy'] for v in z]))/abs(r['Vx'])),round(e(lambda v:v['Txx']+v['Tyy'])),round(e(h('Tzz'))),round(e(h('Pi'))),round(e(h('B_waves')))]
print(d['q'])
# 2D
t=32.; X=(60,146); gg=np.arange(*X,.5)+.25; R=dict(uniform='Y_uniform',today='YN_b30',new='YD_b30'); d['bd']={'x':X,'m':{}}; d['sl']={'bd':{'x':[float(gg[0]),.5]}}
for k,r in R.items():
    a,iv=my.map2(r+'_s1',t,k=='uniform',X); d['bd']['m'][k]=[png(a),iv]; d['sl']['bd'][k]=[[round(float(v),2) for v in slices.prof((f'{r}_s{i}',t,'mv',gg))] for i in(1,2)]; print(k,iv,a.max().round(1),max(max(z) for z in d['sl']['bd'][k]))
json.dump(d,open('p3/data.json','w'),separators=(',',':'),default=float); print(os.path.getsize('p3/data.json'))
