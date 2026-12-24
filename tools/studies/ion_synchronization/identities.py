import sympy as sp
# N=4 generic coarse ions in a cell, symbolic; fine cell known only through its sums
N=4; w=sp.symbols('w1:5',positive=True); x=sp.symbols('x1:5',positive=True); v=sp.symbols('v1:5',real=True)
W,Xb,U,Q,Pf=sp.symbols('W Xb U Q P',real=True)      # fine: mass, <x>, u, sum w X v, sum w (v-u)^2
S=lambda f: sum(w[i]*f(i) for i in range(N))
m0=S(lambda i:1)
# 1. position map
e=sp.symbols('e'); xp=[x[i]+e*x[i]*(1-x[i]) for i in range(N)]
esol=sp.solve(sp.Eq(S(lambda i:xp[i]),m0*Xb),e)[0]
print('center of mass exact :',sp.simplify(S(lambda i:xp[i]).subs(e,esol)-m0*Xb)==0)
print('0->0, 1->1, monotone for |e|<1 :', sp.expand((x[0]+e*x[0]*(1-x[0])).subs(x[0],0)),(x[0]+e*x[0]*(1-x[0])).subs(x[0],1), sp.factor(sp.diff(x[0]+e*x[0]*(1-x[0]),x[0])))
# 2. velocity map, one component, with rational numbers to keep it exact
import random; random.seed(2)
R=lambda a,b: sp.Rational(random.randint(1,999),1000)*(b-a)+a
ws=[R(0,1) for _ in range(N)]; ws=[a/sum(ws) for a in ws]; X=[R(0,1) for _ in range(N)]; V=[R(-3,3) for _ in range(N)]
s=lambda f: sum(ws[i]*f(i) for i in range(N))
xb=s(lambda i:X[i]); u=s(lambda i:V[i]); xx=s(lambda i:(X[i]-xb)**2); vx=s(lambda i:(X[i]-xb)*V[i])
c=[V[i]-u-vx/xx*(X[i]-xb) for i in range(N)]; cc=s(lambda i:c[i]**2)
scale=sp.sqrt((Pf-Q**2/xx)/cc)
Vn=[U+Q/xx*(X[i]-xb)+scale*c[i] for i in range(N)]
print('momentum exact :',sp.simplify(s(lambda i:Vn[i])-U)==0)
print('sum w v X exact :',sp.simplify(s(lambda i:Vn[i]*(X[i]-xb))-Q)==0)
print('pressure exact :',sp.simplify(s(lambda i:(Vn[i]-U)**2)-Pf)==0)
# 3. node deposit depends only on the four sums
X0,vv,ww=sp.symbols('X0 vv ww'); print('order 1 deposit is linear in w, wx, wv, wvx :', sp.expand(ww*(1-X0)),sp.expand(ww*X0),sp.expand(ww*vv*(1-X0)),sp.expand(ww*vv*X0))
# 4. merges: energy lost by 2->1, exact for 4->2
a,b,p,q=sp.symbols('a b p q',positive=True); print('2->1 energy change :',sp.factor((a+b)*((a*p+b*q)/(a+b))**2/2-(a*p**2+b*q**2)/2))
s2,Uu=sp.symbols('s2 U',positive=True); print('4->2 energy :',sp.expand(W/2*((Uu+sp.sqrt(s2))**2+(Uu-sp.sqrt(s2))**2)/2), '= W(U^2+s2)/2')
# 5. selecting i or j with probability w_i/(w_i+w_j) and giving it w_i+w_j: unbiased for every f, with variance
fi,fj=sp.symbols('f_i f_j'); E=a/(a+b)*(a+b)*fi+b/(a+b)*(a+b)*fj; print('pick: mean',sp.simplify(E),' variance',sp.factor(sp.simplify(a/(a+b)*((a+b)*fi)**2+b/(a+b)*((a+b)*fj)**2-E**2)))
print('independent coin (keep with 1/2, double) variance:', sp.expand((2*a*fi)**2/2-(a*fi)**2),'+', sp.expand((b*fj)**2))
