import numpy as np, json, os, re
from tabB import vals
D=lambda n:np.load(f"runs/{n}/digest.npz")
G=[('Mach number, border 8 di behind the front, to t = 30',[('M1.6','Mach 1.6'),('M2','Mach 2'),('M2.5','Mach 2.5'),('M3','Mach 3'),('M4','Mach 4'),('A','Mach 5 (base case)'),('M6.5','Mach 6.5'),('M8','Mach 8')]),
('Border 32 di behind the front, to t = 70',[('WM1.6','Mach 1.6'),('WM2','Mach 2'),('WM2.5','Mach 2.5'),('LD32M3','Mach 3'),('LD32','Mach 5'),('WTi3','Mach 5, hot upstream (Ti = 3)')]),
('Border distance, Mach 5',[('D2','2 di'),('D4','4 di'),('A','8 di'),('LD16','16 di, to t = 70')]),
('Border distance, Mach 3',[('D2M3','2 di'),('D4M3','4 di'),('M3','8 di'),('LD16M3','16 di, to t = 70')]),
('Upstream ion temperature, Mach 5',[('Ti0.05','Ti = 0.05'),('A','Ti = 0.33'),('Ti1.0','Ti = 1'),('Ti3.0','Ti = 3')]),
('Angle between field and shock normal, Mach 5',[('A','90°'),('TH75','75°'),('TH60','60°'),('TH45','45°')]),
('Numerics, Mach 5',[('P25','25 ions per cell'),('P400','400 ions per cell'),('dx1','coarse dx = 1'),('dx025','coarse dx = 0.25'),('dt005','half the time step'),('nu001','hyper-resistivity 0.001'),('nu02','hyper-resistivity 0.02'),('O2','interpolation order 2')])]
def dev(t,m):
    b=json.load(open(f"runs/{t}_none_s1/params.json"))['behind']; lo,hi=-b-20,-b-2
    ref=('LDM3' if t.endswith('M3') else 'LDM5') if t.startswith('LD') else 'A' if re.fullmatch(r'D\d+',t) else 'M3' if t.startswith('D') else t
    return 100*(vals(t,m,lo,hi)[:,:3]/vals(ref,'uniform',lo,hi)[:,:3].mean(0)-1)
rows=[]
for g,it in G:
    r=[]
    for t,l in it:
        o={'l':l}
        for m,k in(('none','a'),('exact','b')):
            d=dev(t,m); o[k]=d[:,0].round(1).tolist(); o[k+'e']=round(float(np.abs(d).mean(0).max()),1)
        r.append(o)
    rows.append({'g':g,'r':r})
ser={}
for k,n in(('ref','LONG_uniform_s1'),('t1','LONG_none_s1'),('t2','LONG_none_s2'),('pair','LONG_pair_s1')):
    d=D(n); v=d['ts_T0_-28_-10']; w=5; s=np.convolve(np.pad(v,(w//2,w//2),'edge'),np.ones(w)/w,'valid'); ser[k]=s[::2].round(2).tolist(); ser['t']=d['t0'][::2].round(1).tolist()
json.dump(dict(map=rows,ser=ser),open('page/data.json','w'),separators=(',',':'))
for g in rows:
    print(g['g']); [print('   ',o['l'],o['ae'],o['be']) for o in g['r']]
for m in ('uniform','none','random','pair','merge4','cell','node','exact','maxwell','merge2'):
    s=[n for n in range(1,13) if os.path.exists(f'runs/A_{m}_s{n}/digest.npz')]; v=vals('A',m,-28,-10); U=vals('A','uniform',-28,-10)[:,:3].mean(0); e=100*(v[:,:3]/U-1)
    print(m,len(s),'T err mean',e[:,0].mean().round(1),'n',e[:,1].mean().round(1),'P',e[:,2].mean().round(1),'worst seed T',np.abs(e[:,0]).max().round(1),'dM max',np.abs(v[:,3]).max().round(2))
for t in ('BAND1','BAND2','EV100','EV300','EV1000'):
    e=[]
    for s in(1,2): d=D(f'{t}_s{s}'); X=d['x0']; k=(X>=-28)&(X<=-10); e.append(100*(d['T0'][k].mean()/U[0]-1))
    print(t,np.round(e,1))
