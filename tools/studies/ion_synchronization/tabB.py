import numpy as np, os, re, json
D=lambda n:np.load(f"runs/{n}/digest.npz")
def vals(pre,m,lo,hi):
    out=[]
    for s in range(1,13):
        f=f"runs/{pre}_{m}_s{s}/digest.npz"
        if not os.path.exists(f): continue
        d=D(f"{pre}_{m}_s{s}"); X=d['x0']; k=(X>=lo)&(X<=hi)
        out.append([d['T0'][k].mean(),d['n0'][k].mean(),d['P0'][k].mean(),100*(d['mass'][-1]/d['mass'][0]-1)])
    return np.array(out)
tags=[]
for l in open('runs_lists/B.txt'):
    m=re.match(r'(.+)_(none|exact|cell|uniform)_s\d+',l.split()[0]); 
    if m and m[1] not in tags: tags.append(m[1])
if __name__=='__main__':
    print(f"{'case':10s}{'T ref':>7s} | {'T today (each seed)':>26s} {'dT%':>6s} {'dn%':>6s} {'dP%':>6s} | {'T exact':>14s} {'dT%':>6s} {'dn%':>6s} {'dP%':>6s} dM%")
    for t in ['A']+tags:
        b=json.load(open(f"runs/{t}_none_s1/params.json"))['behind']; lo,hi=-b-20,-b-2
        ref='A' if re.fullmatch(r'D\d+',t) else 'M3' if t.startswith('D') else t
        u,n,e=vals(ref,'uniform',lo,hi),vals(t,'none',lo,hi),vals(t,'exact',lo,hi); U=u[:,:3].mean(0)
        pc=lambda a:100*(a[:,:3].mean(0)/U-1); a,c=pc(n),pc(e)
        print(f"{t:10s}{U[0]:7.2f} | {' '.join('%.2f'%v for v in n[:6,0]):>26s} {a[0]:6.1f} {a[1]:6.1f} {a[2]:6.1f} | {' '.join('%.2f'%v for v in e[:2,0]):>14s} {c[0]:6.1f} {c[1]:6.1f} {c[2]:6.1f} {np.abs(e[:,3]).max():.2f}")
