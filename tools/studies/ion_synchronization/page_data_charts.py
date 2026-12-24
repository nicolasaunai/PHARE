import json,numpy as np,ana
from tabB import vals
d=json.load(open('page/data2.json')); U=vals('A','uniform',-28,-10)[:,0].mean()
D=lambda n:np.load(f"runs/{n}/digest.npz"); c={}
for e in(4,10,30,100,300,1000):
    r=[]
    for s in(1,2): q=D(f'EV{e}_s{s}'); k=(q['x0']>=-28)&(q['x0']<=-10); r.append(100*(q['T0'][k].mean()/U-1))
    c[e]=round(float(np.mean(r)),1)
d['cad']=c; print(c); d['cool']={}
for m in('uniform','uresE','unu0'):
    g=[]
    for s in(1,2):
        n=f'S_rest_{m}_s{s}'; t,x,N=ana.load(n,'n'); M=np.mean([ana.load(n,'M',z+z)[2].mean(1) for z in 'xyz'],0)/N.mean(1); g.append(100*(M/M[0]-1))
    d['cool'][m]=np.mean(g,0)[::3].round(2).tolist()
print({k:v[-1] for k,v in d['cool'].items()}); json.dump(d,open('page/data2.json','w'),separators=(',',':'))
