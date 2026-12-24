import json,numpy as np
d=json.load(open('page/data2.json')); T={}
for c in 'AT':
    q=json.load(open(f'allq_{c}.json')); r=q['ref']; rows={}
    for m in('none','pair','shape'):
        z=[v for k,v in q['R'].items() if f'_{m}_' in k]; e=lambda f:float(np.mean([100*(f(v)/f(r)-1) for v in z])); g=lambda k:(lambda v:v[k])
        rows[m]=[round(e(g('n'))),round(e(g('Bz'))),round(e(g('Vx'))),round(100*float(np.mean([v['Vy']-r['Vy'] for v in z]))/abs(r['Vx'])),round(e(lambda v:v['Txx']+v['Tyy'])),round(e(g('Tzz'))),round(e(g('Pi'))),round(e(g('B_waves')))]
    T[c]=rows; print(c,rows)
d['q']=T; d['vdf']=json.load(open('vdf.json')); json.dump(d,open('page/data2.json','w'),separators=(',',':'))
