// one coarse cell in 1D, 2D, 3D: what a redraw conserves, how noisy the rest is, is it biased
#include "amr/messengers/ion_synchronizer.hpp"
#include <cstdio>
#include <chrono>
template<std::size_t dim> void test(int ppc, std::vector<std::string> modes){
  using C=PHARE::amr::IonCoarsener<dim>; int constexpr N=1<<dim; int const cells=20,R=40;
  std::mt19937_64 g{3}; std::normal_distribution<double> n; std::uniform_real_distribution<double> u;
  typename C::Cells fine; std::size_t n0=0;
  for(int c=0;c<cells;++c) for(int k=0;k<ppc*N;++k){ typename C::Particle_t p; p.iCell.fill(0); p.iCell[0]=2*c;
    for(std::size_t d=0;d<dim;++d){p.iCell[d]+=(k>>d)&1;p.delta[d]=u(g)*.999999;} bool wind=u(g)<.45; // two groups, as in the shock foot
    p.weight=(u(g)<.5?1.:.4); if(wind)p.v={-4+.6*n(g),.5+.6*n(g),.6*n(g)};else p.v={1+1.1*n(g),-4+1.5*n(g),1.2*n(g)}; auto q=C::toCoarseMesh(p);fine[q.iCell].push_back(q);++n0;}
  auto nodes=[&](auto const&i){std::array<std::array<double,4>,N> r{};for(auto&p:i)for(int k=0;k<N;++k){double s=p.weight;for(std::size_t d=0;d<dim;++d)s*=(k>>d)&1?p.delta[d]:1-p.delta[d];r[k][0]+=s;for(int v=0;v<3;++v)r[k][v+1]+=s*p.v[v];}return r;};
  for(auto&m:modes){ double er=0,ef=0,eT=0,bT=0,b3=0,e3=0,eff=0,cnt=0,kept=0,minw=1e9; auto t0=std::chrono::steady_clock::now();double sec=0;
    for(int s=0;s<R;++s){auto out=fine;C op{m};auto seed=[&](auto const&c){return PHARE::amr::SplitMix64{std::uint64_t(s+1)*1000003u^std::uint64_t(c[0])}();};t0=std::chrono::steady_clock::now();op(out,seed);sec+=std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count();
      for(auto&[c,i]:fine){auto&o=out[c];auto a=C::moments(i),b=C::moments(o);auto T=[](auto&m){return(m.P[0][0]+m.P[1][1]+m.P[2][2])/3/m.w;};double vt=sqrt(T(a));auto r0=nodes(i),r1=nodes(o);
        for(int k=0;k<N;++k){er+=pow(r1[k][0]/r0[k][0]-1,2)/N;for(int v=1;v<4;++v)ef+=pow((r1[k][v]-r0[k][v])/r0[k][0]/vt,2)/N/3;}
        double t=T(b)/T(a)-1;eT+=t*t;bT+=t;auto Q=[&](auto&l){double q=0,w=0;for(auto&p:l){q+=p.weight*pow(p.v[0]-a.u[0],3);w+=p.weight;}return q/w/pow(vt,3);};double q=Q(o)-Q(i);b3+=q;e3+=q*q;
        double w=0,w2=0;for(auto&p:o){w+=p.weight;w2+=p.weight*p.weight;minw=std::min(minw,p.weight);}double W=0,W2=0;for(auto&p:i){W+=p.weight;W2+=p.weight*p.weight;}eff+=w*w/w2/(W*W/W2);kept+=o.size();cnt++;}}
    printf("%zuD ppc %3d %-6s kept %.3f | density %.1e%% flux %.1e%% | T %.2f%% bias %+.3f+-%.3f%% | v^3 noise %.4f bias %+.4f+-%.4f | useful/fine %.3f | %.2f us/fine ion\n",dim,ppc,m.c_str(),kept/n0/R,100*sqrt(er/cnt),100*sqrt(ef/cnt),100*sqrt(eT/cnt),100*bT/cnt,100*sqrt(eT/cnt/cnt),sqrt(e3/cnt),b3/cnt,sqrt(e3)/cnt,eff/cnt,1e6*sec/n0/R);}
}
int main(int c,char**v){int d=atoi(v[1]);std::vector<std::string> m{"random","pair","shape"};for(int p:{25,50,100}){if(d==1)test<1>(p,m);if(d==2)test<2>(p,m);if(d==3)test<3>(p,m);}}
