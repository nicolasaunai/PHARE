"""velocity distributions outside the border: b4 and all against the same place in the reference; wrong % / noise %"""
import particles as ph,numpy as np,phc,ana,os
import sys
for c in sys.argv[1:]:
    p=ana.params(f'{c}_b4_s1'); B,A=p['behind'],p['ahead']
    for side,(a,b) in(('behind',(-B-4,-B)),('ahead',(A,A+3))):
        g={}
        for m in('ref','b4','all','none'):
            q=[ph.ions(f'{c}_{m}_s{s}',t,0)[:3] for s in(1,2) for t in(15.,20.,25.,30.) if os.path.exists(f'runs/{c}_{m}_s{s}/params.json')]; g[m]=tuple(np.concatenate(z) for z in zip(*q))
        print(c,side,' '.join(f'| {m}: '+phc.cmp(g[m],g['ref'],a,b) for m in('b4','all','none')),'| b4 vs all: '+phc.cmp(g['b4'],g['all'],a,b))
