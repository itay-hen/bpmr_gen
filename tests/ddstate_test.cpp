// DDState (edd.h) vs log_edd: builds and random add/remove walks over spreads 0.5-400 and q up to
// ~400, rebuilding whenever the running error bound exceeds 1e-10. Fails if any value is off by > 1e-9.
#include "edd.h"
#include <random>
int main(){ std::mt19937 g(3); double worst=0; long n=0, notacc=0, rebuilt=0;
 for(double sp: {0.5, 5.0, 40.0, 150.0, 400.0}) for(int q0: {0,1,3,10,50,200}) {
  std::uniform_real_distribution<double> u(-sp/2, sp/2); double beta=1.0;
  std::vector<double> E(q0+1); for(auto&e:E) e=u(g);
  DDState D; if(!D.build(E.data(), E.size(), beta)) { printf("build refused sp=%g\n", sp); continue; }
  for(int step=0; step<400; step++){
    if (g()%2 && E.size()>2) { int k=g()%E.size(); D.remove(-beta*E[k]); E.erase(E.begin()+k); }
    else { double x=u(g); if(!D.covers(-beta*x)) continue; D.add(-beta*x); E.push_back(x); }
    if(!D.accurate(1e-10)) { notacc++; D.build(E.data(),E.size(),beta); rebuilt++; }
    int q=E.size()-1; double v=q*std::log(beta)+D.log_value(), ref=log_edd(E,beta);
    double err=std::fabs(v-ref)/std::max(1.0,std::fabs(ref)); worst=std::max(worst,err); n++;
    if(err>1e-9) printf("BAD sp=%g q=%d err=%.2e bound=%.2e\n", sp,q,err,D.err()/D.sum());
  } }
 printf("checks %ld  max rel err %.2e  rebuilds after bound tripped %ld\n", n, worst, rebuilt);
 return worst > 1e-9; }
