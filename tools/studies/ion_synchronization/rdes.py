import ran,sys,numpy as np,warnings; warnings.filterwarnings('ignore')
# squares under the fine level: near the sheet (|y-ys|<2.4) all along, and next to the left/right borders
for r in sys.argv[2:]:
    for t in map(float,sys.argv[1].split(',')):
        D=ran.desync(r,t,b=1.6,band=1.6 if not r.startswith('RX') else 3.2); yy=np.minimum(abs(D['Y']-6.4),abs(D['Y']-19.2)); near=(yy<2.4)[None,:]
        print(r,t,'|'.join(f"{k}: "+' '.join(f'{a} {b:+.2f}' if a in('V',) else f'{a} {b:+.1f}' for a,b in ran.drms(D,D[s]&near).items()) for k,s in(('whole','cov'),('border','edge'))))
