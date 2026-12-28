// dual-number omega sums vs the explicit sum over k of exp(log_edd(E u {E_k}) - log_edd(E))/beta
#include "edd.h"
#include <random>
#include <chrono>
int main(){ std::mt19937 g(5); double worst=0, wlog=0; double tn=0, to=0; int ncase=0;
 int qs[]={0,1,2,4,10,30,80,200,400}; double sps[]={1e-6,0.3,3,30,150,400};
 for(int q:qs) for(double sp:sps) for(int rep=0;rep<2;rep++) for(int tr=0;tr<3;tr++){
  std::uniform_real_distribution<double> u(0,sp), ul(-2,3); std::vector<double> E(q+1);
  for(auto&e:E) e=u(g); if(rep) for(int i=1;i<=q;i+=2) E[i]=E[i/3];
  const int nobs=3; std::vector<double> lam((size_t)nobs*(q+1)); for(auto&x:lam) x=ul(g);
  for(int k=0;k<=q;k++) lam[(size_t)2*(q+1)+k]=1.0;               // third observable: constant 1 (sum of weights)
  double beta=1.0;
  auto t0=std::chrono::steady_clock::now();
  double lf=log_edd(E,beta); std::vector<double> ref(nobs,0);
  for(int k=0;k<=q;k++){ std::vector<double> E2=E; E2.push_back(E[k]); double om=std::exp(log_edd(E2,beta)-lf)/beta; for(int o=0;o<nobs;o++) ref[o]+=om*lam[(size_t)o*(q+1)+k]; }
  auto t1=std::chrono::steady_clock::now();
  DirScratch W; std::vector<double> out(nobs); double lf2=log_dd_dirs(E.data(),q+1,beta,lam.data(),nobs,out.data(),W);
  auto t2=std::chrono::steady_clock::now();
  to+=std::chrono::duration<double>(t1-t0).count(); tn+=std::chrono::duration<double>(t2-t1).count(); ncase++;
  wlog=std::max(wlog, std::fabs(lf2-lf)/std::max(1.0,std::fabs(lf)));
  for(int o=0;o<nobs;o++){ double e=std::fabs(out[o]-ref[o])/std::max(1.0,std::fabs(ref[o])); if(e>worst){worst=e;} if(e>1e-9) printf("BAD q=%d sp=%g rep=%d o=%d new=%.15g ref=%.15g\n",q,sp,rep,o,out[o],ref[o]); }
 }
 printf("cases %d  max rel diff omega-sums %.2e  max rel diff log|f| %.2e  time explicit %.3fs dual %.3fs\n",ncase,worst,wlog,to,tn); }
