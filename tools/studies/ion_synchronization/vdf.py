import h5py,json,numpy as np
def get(run,t):
    P=json.load(open(f'runs/{run}/params.json')); h=P['dx']/(2 if P['level']=='uniform' else 1)
    with h5py.File(f'runs/{run}/ions_pop_protons_domain.h5') as f:
        q=[(p['iCell'][:,0],p['delta'][:,0],p['v'][:],p['weight'][:,0]) for p in f['t'][f'{t:.10f}']['pl0'].values()]
    c,d,v,w=[np.concatenate(z) for z in zip(*q)]; x=(c+d)*h-P['x0']; m=(x>=-28)&(x<=-10); return v[m],w[m]/w[m].sum()
b=np.linspace(-9,7,33); H={}; S={}
for r in('PH_uniform','PH_uniform2','PH_none','PH_pair','PH_shape'):
    hs=[];st=[]
    for t in(20,25,30):
        v,w=get(r,t); hx=np.histogram(v[:,0],b,weights=w)[0]; hy=np.histogram(v[:,1],b+1,weights=w)[0]; h2=np.histogram2d(v[:,0],v[:,1],(b[::2],b[::2]+1),weights=w)[0]; hs.append((hx,hy,h2.ravel()))
        u=(w[:,None]*v).sum(0); s2=((v[:,:2]-u[:2])**2).sum(1); T=(w*s2).sum()/2; st.append((u[0],u[1],T,(w*s2**2).sum()/T**2/8,(w*(s2>25)).sum()*100,len(w)))
    H[r]=[np.mean([q[i] for q in hs],0) for i in range(3)]; S[r]=np.mean(st,0)
ref=[(H['PH_uniform'][i]+H['PH_uniform2'][i])/2 for i in range(3)]; fs=(S['PH_uniform']+S['PH_uniform2'])/2
print('misplaced ions, % (half the sum of |differences|): vx, vy, vx-vy plane')
for r in H: print(f'{r:12s}',*(f'{50*np.abs(H[r][i]-ref[i]).sum():.1f}' for i in range(3)),'| Vx %.2f Vy %.2f Tperp %.2f flatness %.3f ions beyond 5 VA %.2f%% n %d'%tuple(S[r]))
json.dump(dict(b=b.round(3).tolist(),ref=(ref[0]/.5).round(4).tolist(),refy=(ref[1]/.5).round(4).tolist(),**{k:(H['PH_'+k][0]/.5).round(4).tolist() for k in('none','pair','shape')},**{k+'y':(H['PH_'+k][1]/.5).round(4).tolist() for k in('none','pair','shape')}),open('vdf.json','w'))
