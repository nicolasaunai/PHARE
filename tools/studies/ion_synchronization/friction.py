"""ion momentum gained along z, against eta * int n Jz dx = eta L k / 8"""
import h5py, numpy as np, sys, ana
for name in sys.argv[1:]:
    P=ana.params(name); t,x,F=ana.load(name,"F","z"); q=F[:,:-1].sum(1)*(x[1]-x[0]); k=2*np.pi/P["w"]
    m=(t<=2.01); print(f"{name:16s} dPz/dt measured {np.polyfit(t[m],q[m],1)[0]:+.4f}   eta int(n Jz) = {P['eta']*P['L']*k/8:+.4f}  final Pz change {q[-1]-q[0]:+.4f}")
