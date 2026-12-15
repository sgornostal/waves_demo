// Headless checks of the fixed-point rules and decompositions. Build target: waves_check
#include "Waves.h"
#include <cstdio>
#include <functional>
using namespace waves;
void run(const char* name, std::function<Samples(double)> f){ NodeTracker t; for(int k=0;k<4000;k++) t.push(f(k));
  auto fp=t.fixedPoints(); printf("%-34s fixed points %zu:", name, fp.size()); for(double x:fp) printf(" %.3f",x); printf("\n"); }
int main(){ const int N=601;
 for(int n=1;n<=3;n++){ Mode m{n}; char b[64]; snprintf(b,64,"mode %d",n); run(b,[&](double t){return m.sample(t,N);}); }
 Mode m2{2},m4{4},m3{3},m1{1},m1pi{1,1,kPi},m6{6};
 run("mode2 + mode4",[&](double t){return add(m2.sample(t,N),m4.sample(t,N));});
 run("mode2 + mode3",[&](double t){return add(m2.sample(t,N),m3.sample(t,N));});
 run("mode2 + mode6",[&](double t){return add(m2.sample(t,N),m6.sample(t,N));});
 run("mode2 x mode3",[&](double t){return mul(m2.sample(t,N),m3.sample(t,N));});
 run("mode1 - mode1 (same)",[&](double t){return sub(m1.sample(t,N),m1.sample(t,N));});
 run("mode1 + mode1 shifted by pi",[&](double t){return add(m1.sample(t,N),m1pi.sample(t,N));});
 run("(mode2+mode3)^2",[&](double t){return square(add(m2.sample(t,N),m3.sample(t,N)));});
 // split check: standing == half right + half left mover
 double err=0; for(int t=0;t<300;t++){ auto s=m3.sample(t,N); auto r=add(travelling(3,0.5,0,1,t,N),travelling(3,0.5,0,-1,t,N)); for(int i=0;i<N;i++) err=std::max(err,std::abs(s[i]-r[i])); }
 printf("standing = right+left movers, max error %.1e\n",err);
 // pluck spectrum
 auto pm=pluck(0.5,1,N); printf("pluck at middle, b1..b6:"); for(int n=1;n<=6;n++) printf(" %+.3f",project(pm,n)); printf("\n");
 auto pt=pluck(1.0/3,1,N); printf("pluck at 1/3,    b1..b6:"); for(int n=1;n<=6;n++) printf(" %+.3f",project(pt,n)); printf("\n");
 auto pr=mul(m2.sample(0,N),m3.sample(0,N)); printf("mode2 x mode3 at t=0, b1..b8:"); for(int n=1;n<=8;n++) printf(" %+.3f",project(pr,n)); printf("\n");
}
