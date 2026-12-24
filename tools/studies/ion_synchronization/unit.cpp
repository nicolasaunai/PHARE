#include "amr/messengers/ion_synchronizer.hpp"
#include <cstdio>
using C = PHARE::amr::IonCoarsener<1>;
int main(){
  std::mt19937_64 g{3}; std::normal_distribution<double> n; std::uniform_real_distribution<double> u;
  C::Cells fine; 
  for(int c=0;c<40;++c) for(int k=0;k<200;++k){ C::Particle_t p; p.iCell={c}; p.delta={u(g)*.999999};
     bool beam=u(g)<.2; p.weight=(u(g)<.5?1.:.5)*(1+.05*c); p.v={(beam?6:-2)+n(g),1+2*n(g),.5*n(g)+.3*c/40.}; auto q=C::toCoarseMesh(p); fine[q.iCell].push_back(q);}
  printf("%-8s %5s %9s %9s %9s %9s %9s %9s %9s\n","mode","N/N0","mass","momentum","energy","Pxx cell","q (heat)","node rho","node flux");
  for(std::string m: {"copy","random","pair","merge2","merge4","cell","node","exact","maxwell"}){
    double em=0,ep=0,ee=0,ex=0,eq=0,er=0,ef=0,N0=0,N=0; int R=20; int cnt=0;
    for(int s=0;s<R;++s){ auto cells=fine; C op{m}; op(cells,[&](auto const&c){return PHARE::amr::SplitMix64{std::uint64_t(s+1)*1000003u^std::uint64_t(c[0])}();});
      std::map<int,double> r0,r1,f0,f1;
      auto dep=[](C::Cells&a,std::map<int,double>&r,std::map<int,double>&f){for(auto&[c,i]:a)for(auto&p:i){r[c[0]]+=p.weight*(1-p.delta[0]);r[c[0]+1]+=p.weight*p.delta[0];f[c[0]]+=p.weight*p.v[0]*(1-p.delta[0]);f[c[0]+1]+=p.weight*p.v[0]*p.delta[0];}};
      dep(fine,r0,f0);dep(cells,r1,f1);
      for(auto&[k,v]:r0){er+=pow(r1[k]/v-1,2)/r0.size();ef+=pow((f1[k]-f0[k])/v/2,2)/r0.size();}
      for(auto&[c,i]:fine){auto a=C::moments(i),b=C::moments(cells[c]);N0+=i.size();N+=cells[c].size();
        auto E=[](auto&m){return m.P[0][0]+m.P[1][1]+m.P[2][2]+m.w*(m.u[0]*m.u[0]+m.u[1]*m.u[1]+m.u[2]*m.u[2]);};
        auto Q=[](auto&v){double q=0,t=0;auto m=C::moments(v);for(auto&p:v)q+=p.weight*pow(p.v[0]-m.u[0],3);return q/m.w;};
        double vt=sqrt(a.P[0][0]/a.w);
        em+=pow(b.w/a.w-1,2);ep+=pow((b.u[0]*b.w-a.u[0]*a.w)/a.w/vt,2);ee+=pow(E(b)/E(a)-1,2);ex+=pow(b.P[0][0]/a.P[0][0]-1,2);eq+=pow((Q(cells[c])-Q(i))/pow(vt,3),2);cnt++;}}
    auto r=[&](double x,int k){return sqrt(x/k);};
    printf("%-8s %5.3f %9.1e %9.1e %9.1e %9.1e %9.1e %9.1e %9.1e\n",m.c_str(),N/N0,r(em,cnt),r(ep,cnt),r(ee,cnt),r(ex,cnt),r(eq,cnt),r(er,R),r(ef,R));}
}
