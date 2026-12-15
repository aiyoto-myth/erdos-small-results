/* Method A (verification): running max F(n)=max_{m<n composite} m+lpf(m), via segmented lpf sieve.
   Prints all n in [5,N] with F(n) <= n  (== Erdos 430 "all terms prime").
   usage: ./sieve_check N */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
int main(int argc,char**argv){
  uint64_t N=strtoull(argv[1],0,10);
  uint64_t R=(uint64_t)sqrtl((long double)N)+2;
  char*isc=calloc(R+1,1); uint32_t*pr=malloc(sizeof(uint32_t)*(R+1)); size_t np=0;
  for(uint64_t i=2;i<=R;i++){ if(!isc[i]){pr[np++]=i; for(uint64_t j=i*i;j<=R;j+=i)isc[j]=1;} }
  const uint64_t S=1<<22; uint32_t*lp=malloc(sizeof(uint32_t)*S);
  uint64_t F=0; long cnt=0;
  for(uint64_t lo=2; lo<N; lo+=S){
    uint64_t hi=lo+S; if(hi>N) hi=N;           /* segment m in [lo,hi) */
    memset(lp,0,sizeof(uint32_t)*(hi-lo));
    for(size_t i=0;i<np;i++){ uint64_t p=pr[i]; if(p*p>=hi) break;
      uint64_t st=((lo+p-1)/p)*p; if(st<p*p) st=p*p;
      for(uint64_t j=st;j<hi;j+=p) if(!lp[j-lo]) lp[j-lo]=p; }
    for(uint64_t m=lo;m<hi;m++){
      /* before including m: F = F(m) over composites < m ; n=m */
      if(m>=5 && F<=m){ printf("%lu\n",m); cnt++; }
      if(lp[m-lo]){ uint64_t v=m+lp[m-lo]; if(v>F)F=v; }
    }
  }
  if(N>=5 && F<=N){ printf("%lu\n",N); cnt++; }
  fprintf(stderr,"count=%ld\n",cnt);
}
