"""is a band of 4 cells enough where reflected ions make the hidden ions wrong over a whole gyroradius? border inside the foot, Mach 8, tilted field.
b4 (redraw near the border), all (redraw everything), none (today), against ref (fine cells everywhere). Plasma outside the fine level, on each side, t = 15 to 30:
n, T, and the nongyrotropy: (Txx-Tyy)/(Txx+Tyy) and Txy/(Txx+Tyy) (x,y across the field for theta=90)"""
import ana,numpy as np,glob,os,sys
def meas(r,B,A):
    c=f'runs/{r}/foot.npy'
    if os.path.exists(c): return list(np.load(c))
    o=meas_(r,B,A); np.save(c,o); return o
def meas_(r,B,A):
    q=ana.ions(r); X=q['x']-ana.params(r)['x0']; k=q['t']>=15; xy=ana.load(r,'M','xy')[2]/q['n']-q['V'][0]*q['V'][1]; o=[]
    for a,b in((-B-8,-B-.5),(A+.5,A+4)):
        s=(X>=a)&(X<=b); w=q['n'][k][:,s]; m=lambda f:(w*f[k][:,s]).sum()/w.sum(); xx,yy=m(q['Txx']),m(q['Tyy']); o+=[w.mean(),m(q['T']),(xx-yy)/(xx+yy),m(xy)/(xx+yy)]
    return o
if __name__=='__main__':
    for c in sys.argv[1:]:
        print(c,'behind: n T (xx-yy) xy | ahead: same')
        for m in('ref','b4','all','none','coarse'):
            R=[]
            for s in(1,2,3):
                r=f'{c}_{m}_s{s}'
                if os.path.exists(f'runs/{r}/params.json'): p=ana.params(r); R.append(meas(r,p['behind'],p['ahead']))
            if R: R=np.array(R); print(f'  {m:5s}{len(R)}',' '.join(f'{v:7.3f}' for v in R.mean(0)),'| spread',' '.join(f'{v:.3f}' for v in R.std(0)))
