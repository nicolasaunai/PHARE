"""if the density and ion flux are kept at t^n deep under the fine level, how far does it spread in one PPC step? 1D, the electric field of PHARE (ohm.hpp), nodes counted in coarse cells.
The held nodes are given a random error; a value is touched if it changes at all. Distances: from the outermost held node (0) towards the border"""
import numpy as np
h,dt,Te,nu=.5,.01,.2,.005; N=80; K=40; rng=np.random.default_rng(1); R1=lambda a:np.roll(a,-1); L1=lambda a:np.roll(a,1); lap=lambda a:(R1(a)-2*a+L1(a))/h**2; m=lambda a:.5*(a+R1(a))
def ohm(n,fx,fy,B): J=-(B-L1(B))/h; q=B/m(n); g=q*m(fx); return -q*m(fy-J)-Te*(R1(n)-n)/h/m(n), .5*(g+L1(g))-nu*lap(J)
far=lambda B,E:B-dt*(R1(E)-E)/h
r=lambda a,b:a+b*rng.random(N); B,n0,fx0,fy0=r(1,.3),r(1,.3),r(-3,.3),r(0,.3); n1,fx1,fy1=r(1,.3),r(-3,.3),r(0,.3); n2,fx2,fy2=r(1,.3),r(-3,.3),r(0,.3)
def step(e): # e: error on the held nodes K..K+20
    p=lambda a:a+e; E,F=ohm(n0,fx0,fy0,B); B1=far(B,F); E1,F1=ohm(n0,fx0,fy0,B1); B2=far(B,.5*(F+F1)); E2,F2=ohm(p(n1),p(fx1),p(fy1),B2); b=far(B,.5*(F+F2)); e3,f3=ohm(p(n2),p(fx2),p(fy2),b)
    g=lambda ex:.5*(ex+L1(ex)); return dict(B2=(B2,.5),E2y=(F2,0),E2x_gathered=(g(E2),0),Bnew=(b,.5),Enew_y=(f3,0),Enew_x=(e3,.5))
z=np.zeros(N); e=z.copy(); e[K:K+20]=.1*rng.random(20); a,b=step(z),step(e)
for k in a:
    d=np.abs(a[k][0]-b[k][0])[10:K+10]; i=np.flatnonzero(d>1e-14); s=a[k][1]
    print(f'{k:13s}','untouched' if not len(i) else f'touched up to {K-(i[0]+10+s):.1f} cells before the held nodes; change there, by distance:',[] if not len(i) else [(K-(j+10+s),float(f"{d[j]:.1e}")) for j in i[:6]])
