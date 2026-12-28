#include "edd.h"
int main(){ int n; double beta; while(scanf("%lf %d",&beta,&n)==2){ std::vector<double> E(n); for(auto&e:E) scanf("%lf",&e); printf("%.17g\n",log_edd(E,beta)); } }
