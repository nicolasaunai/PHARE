"""is it the way the PPC steps are coupled across levels? coarse ions, never replaced, moved in the fields of a run with fine cells everywhere.
At each coarse step B, E, n and the ion flux are overwritten by the fine ones, as after a synchronization. What changes is the field of the final push:
 today : 1/2 (E^n + E2), E2 from Ohm's law with the density and flux of the coarse ions themselves (second prediction of PPC), as under a fine level now
 first : 1/2 (E^n + E1), E1 the first prediction, made of fine quantities only
 fine  : 1/2 (E^n + E^n+1), both ends from the fine run: possible only after the fine level has done its steps
 alone : the same coarse code with nothing overwritten (coarse cells everywhere): checks this small code against PHARE
perpendicular shock: Bz, Ex, Ey, Vx, Vy; order 1. usage: coupling.py out.npz mode seed [ppc]"""
import numpy as np,sys,ana,json
out,mode,seed=sys.argv[1:4]; ppc=int(sys.argv[4]) if len(sys.argv)>4 else 100; R='CPL_u'; P=ana.params(R); dt=P['dt']; h=P['dx']; Te=P['Te']; nu=P['nu']
G=lambda q,c=None:ana.load(R,q,c)
try: z=np.load('runs/CPL_u/master.npz'); Ex,Ey,Bz,N,Fx,Fy,Tf,xf=[z[k] for k in('Ex','Ey','Bz','N','Fx','Fy','Tf','xf')]
except FileNotFoundError:
    dual=lambda a:.5*(a[:,::2]+a[:,1::2]); fw=lambda a:(lambda p:.25*np.roll(p,1,1)[:,::2]+.5*p[:,::2]+.25*np.roll(p,-1,1)[:,::2])(a[:,:-1])
    Ex=dual(G('E','x')[2]); Ey=G('E','y')[2][:,:-1:2]; Bz=dual(G('B','z')[2]); q=ana.ions(R); N=fw(q['n']); Fx=fw(q['n']*q['V'][0]); Fy=fw(q['n']*q['V'][1]); Tf=q['T'][::50]; xf=q['x']; np.savez('runs/CPL_u/master.npz',Ex=Ex,Ey=Ey,Bz=Bz,N=N,Fx=Fx,Fy=Fy,Tf=Tf,xf=xf)
if mode=='control': z=np.load('runs/CPL_u/masterf.npz'); Ex,Ey,Bz,N,Fx,Fy=[z[k].astype(float) for k in('Ex','Ey','Bz','N','Fx','Fy')]; h/=2
nx=N.shape[1]; L=nx*h; steps=len(N)-1; rng=np.random.default_rng(100+int(seed)); r,T2,B2,x0,M=P['r'],P['T2'],P['B2'],P['x0'],P['mach']; xr=x0+P['up']
def mix(x): s=np.clip((x-xr)/(L-xr),0,1); s=s*s*(3-2*s); return np.where(x<xr,.5*(1-np.tanh((x-x0)/.5)),s)
xc=(np.arange(nx)+.5)*h; mc=mix(xc); n0=1+(r-1)*mc; k=np.repeat(np.arange(nx),ppc); x=(k+rng.random(len(k)))*h; w=n0[k]/ppc; v=rng.normal(size=(3,len(k)))*np.sqrt(P['Ti']+(T2-P['Ti'])*mc)[k]; v[0]-=M/n0[k]
def dep(x,*q): # on the nodes
    s=x/h; i=s.astype(np.int64); d=s-i; i%=nx; j=(i+1)%nx; return [np.bincount(i,w*(1-d)*a,nx)+np.bincount(j,w*d*a,nx) for a in q]
R1=lambda a:np.roll(a,-1); L1=lambda a:np.roll(a,1)
lap=lambda a:(R1(a)-2*a+L1(a))/h**2
def ohm(n,fx,fy,B): # Ex on the centres, Ey on the nodes; without and with the hyper-resistive term
    J=-(B-L1(B))/h; m=lambda a:.5*(a+R1(a)); q=B/m(n); ex=-q*m(fy-J)-Te*(R1(n)-n)/h/m(n); g=q*m(fx); ey=.5*(g+L1(g)); return ex,ey-nu*lap(J) # as in ohm.hpp: no work on the electrons
far=lambda B,E:B-dt*(R1(E)-E)/h
def push(ex,ey,B):
    J=-(B-L1(B))/h; ey=ey+nu*lap(J); xm=(x+.5*dt*v[0])%L; s=xm/h; i=s.astype(np.int64); d=s-i; i%=nx; j=(i+1)%nx; ein=ey[i]*(1-d)+ey[j]*d; en=.5*(ex+L1(ex)); e=en[i]*(1-d)+en[j]*d # Ex gathered through the moment nodes, as in the interpolator
    bn=.5*(B+L1(B)); b=bn[i]*(1-d)+bn[j]*d
    c=.5*dt; ax=v[0]+c*e; ay=v[1]+c*ein; q=c*b; f=1/(1+q*q); bx=((1-q*q)*ax+2*q*ay)*f; by=((1-q*q)*ay-2*q*ax)*f; V=np.stack([bx+c*e,by+c*ein,v[2]]); return (xm+.5*dt*V[0])%L,V
one=1.; S=[];E0,F0,B0,n_,fx_,fy_=Ex[0],Ey[0],Bz[0],N[0],Fx[0],Fy[0]
for t in range(steps+1):
    if t%50==0:
        a=dep(x,one,*v,(v**2).sum(0)); n=a[0]; T=(a[4]/n-sum((q/n)**2 for q in a[1:4]))/3; S.append((n,T,a[1]/n))
        if t%250==0: X=np.arange(nx)*h-x0; m=(X>=-40)&(X<=-10); print(mode,seed,'t',t*dt,'n,T behind',n[m].mean().round(2),T[m].mean().round(2),'| -18..-10',n[(X>=-18)&(X<=-10)].mean().round(2),T[(X>=-18)&(X<=-10)].mean().round(2),flush=True)
    if t==steps: break
    if mode!='alone': E0,F0,B0,n_,fx_,fy_=Ex[t],Ey[t],Bz[t],N[t],Fx[t],Fy[t]
    if mode in('fine','control'): x,v=push(.5*(E0+Ex[t+1]),.5*(F0+Ey[t+1]),.5*(B0+Bz[t+1])); continue
    B1=far(B0,F0); e,f=ohm(n_,fx_,fy_,B1); a=(.5*(E0+e),.5*(F0+f),.5*(B0+B1))
    if mode=='first': x,v=push(*a); continue
    xp,vp=push(*a); m=dep(xp,one,vp[0],vp[1]); B2_=far(B0,a[1]); e,f=ohm(*m,B2_); a=(.5*(E0+e),.5*(F0+f),.5*(B0+B2_)); x,v=push(*a)
    if mode=='alone': B0=far(B0,a[1]); n_,fx_,fy_=dep(x,one,v[0],v[1]); E0,F0=ohm(n_,fx_,fy_,B0)
np.savez(out,x=np.arange(nx)*h-x0,n=[s[0] for s in S],T=[s[1] for s in S],Vx=[s[2] for s in S],t=np.arange(len(S))*.5)
