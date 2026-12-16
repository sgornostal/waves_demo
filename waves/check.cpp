// Headless checks of the fixed-point rules and decompositions. Build target: waves_check
#include "Waves.h"
#include "Quantum.h"
#include <cstdio>
#include <functional>
using namespace waves;
void run(const char* name, std::function<Samples(double)> f){ NodeTracker t; for(int k=0;k<4000;k++) t.push(f(k));
  auto fp=t.fixedPoints(); printf("%-34s fixed points %zu:", name, fp.size()); for(double x:fp) printf(" %.3f",x); printf("\n"); }
void quantumChecks(){ using namespace waves::quantum; const int N=601; std::mt19937 rng(1);
 printf("\n-- quantum particle in a box --\n");
 for(int n=1;n<=3;n++){ NodeTracker t; State s=level(n); for(int k=0;k<1200;k++){ t.push(magnitude(sample(s,N))); evolve(s,1);} printf("level %d: zeros that stay fixed %zu\n",n,t.fixedPoints().size()); }
 { NodeTracker t; State s=mix(1,3); for(int k=0;k<1200;k++){ t.push(magnitude(sample(s,N))); evolve(s,1);} printf("mix 1+3: zeros that stay fixed %zu\n",t.fixedPoints().size()); }
 { NodeTracker t; State s=mix(2,4); for(int k=0;k<1200;k++){ t.push(magnitude(sample(s,N))); evolve(s,1);} printf("mix 2+4: zeros that stay fixed %zu\n",t.fixedPoints().size()); }
 { State a=level(3); auto d0=density(sample(a,N)); evolve(a,437); auto d1=density(sample(a,N)); double e=0; for(int i=0;i<N;i++) e=std::max(e,std::abs(d0[i]-d1[i])); printf("level 3: |psi|^2 change after 437 ticks %.1e (stationary)\n",e); }
 State p0=packet(0.3,0.05,8*kPi); auto s0=stats(p0); printf("packet: norm %.6f  x %.3f dx %.4f  p %.2f (8pi=%.2f) dp %.2f  dx*dp %.4f (>=0.5)\n",s0.norm,s0.x,s0.dx,s0.p,8*kPi,s0.dp,s0.dx*s0.dp);
 { State p=p0; for(double t: {75.0/2, 300.0, 600.0, 1200.0}){ State q=p0; evolve(q,t); auto st=stats(q); printf("  t=%6.1f  norm %.6f  <E>/E1 %.4f  x %.3f dx %.4f  overlap with start %.4f\n",t,st.norm,st.E/E1,st.x,st.dx,overlap(p0,q)); } }
 { State q=p0; evolve(q,600); auto d=density(sample(q,N)), d0=density(sample(p0,N)); double e=0; for(int i=0;i<N;i++) e=std::max(e,std::abs(d[i]-d0[N-1-i])); printf("  half revival t=600: mirror image of start, max error %.1e\n",e); }
 { State m=mix(2,5); int c2=0,c5=0,other=0; for(int n: drawEnergies(m,rng,20000)) (n==2?c2:n==5?c5:other)++; printf("measure E on (|2>+|5>)/sqrt2 x20000: n=2 %.3f  n=5 %.3f  other %d\n",c2/2e4,c5/2e4,other); }
 { State s=level(4); bool same=true; for(int k=0;k<100;k++){ State q=s; same&=measureEnergy(q,rng)==4; } printf("measure E on level 4 x100: always 4? %s\n",same?"yes":"no"); }
 { State g=level(2); const int B=20; std::vector<int> h(B); const int M=40000; for(double x: drawPositions(g,rng,M)) h[std::min(B-1,int(x*B))]++;
   printf("measure x on level 2 x%d, histogram vs Born |psi|^2:\n",M); for(int b=0;b<B;b++){ double a=(double)b/B, z=a+1.0/B; double pr=(z-a)-(std::sin(4*kPi*z)-std::sin(4*kPi*a))/(4*kPi); printf("   [%.2f] %.4f  %.4f\n",a,(double)h[b]/M,pr);} }
 { State q=level(1); measurePosition(q,rng); auto st=stats(q); printf("after x-measurement: dx %.4f dp %.2f dx*dp %.3f, levels with p>1%%:",st.dx,st.dp,st.dx*st.dp); auto pr=levelProbs(q); int c=0; for(double v:pr) c+=v>0.01; printf(" %d\n",c); }
}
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
 quantumChecks();
}
