/* Margin statistics for F(n)-n (Erdos 385 parts ii / variant), F(n)=max_{m<n composite} m+lpf(m).
   Output: for t=0..T, the largest n<=N (n>=5) with F(n)-n <= t, and per decade min (F(n)-n)/sqrt(n).
   usage: ./margin N T */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
int main(int argc,char**argv){
  uint64_t N=strtoull(argv[1],0,10); int T=atoi(argv[2]);
  uint64_t R=(uint64_t)sqrtl((long double)N)+2;
  char*isc=calloc(R+1,1); uint32_t*pr=malloc(sizeof(uint32_t)*(R+1)); size_t np=0;
  for(uint64_t i=2;i<=R;i++){ if(!isc[i]){pr[np++]=i; for(uint64_t j=i*i;j<=R;j+=i)isc[j]=1;} }
  const uint64_t S=1<<22; uint32_t*lp=malloc(sizeof(uint32_t)*S);
  uint64_t F=0; uint64_t *last=calloc(T+1,8); long *cnt=calloc(T+1,sizeof(long));
  double dmin[25]; uint64_t darg[25]; for(int i=0;i<25;i++){dmin[i]=1e30;darg[i]=0;}
  for(uint64_t lo=2; lo<=N; lo+=S){
    uint64_t hi=lo+S; if(hi>N+1) hi=N+1;
    memset(lp,0,sizeof(uint32_t)*(hi-lo));
    for(size_t i=0;i<np;i++){ uint64_t p=pr[i]; if(p*p>=hi) break;
      uint64_t st=((lo+p-1)/p)*p; if(st<p*p) st=p*p;
      for(uint64_t j=st;j<hi;j+=p) if(!lp[j-lo]) lp[j-lo]=p; }
    for(uint64_t n=lo;n<hi;n++){
      if(n>=5){ int64_t g=(int64_t)F-(int64_t)n;
        if(g<=T){ int t0=g<0?0:(int)g; last[t0]=n; cnt[t0]++; }
        int d=(int)floor(log10((double)n)); double r=(double)g/sqrt((double)n);
        if(n>=100 && r<dmin[d]){dmin[d]=r;darg[d]=n;} }
      if(lp[n-lo]){ uint64_t v=n+lp[n-lo]; if(v>F)F=v; }
    }
  }
  printf("# N=%lu\n# t  largest_n_with_F(n)-n<=t  count_with_F(n)-n==t (t=0: <=0); rows t<=100 and every 100th\n",N);
  uint64_t L=0; for(int t=0;t<=T;t++){ if(last[t]>L)L=last[t]; if(t<=100||t%100==0) printf("%d %lu %ld\n",t,L,cnt[t]); }
  printf("# decade  min (F(n)-n)/sqrt(n)  argmin\n");
  for(int d=2;d<25;d++) if(darg[d]) printf("1e%d %.4f %lu\n",d,dmin[d],darg[d]);
}
