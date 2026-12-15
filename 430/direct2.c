/* Method B, optimized. Same criterion as direct.c:
   n>=5 all-prime  <=>  for every prime p with p*p<n, p not dividing n, floor(n/p) has a prime factor < p.
   - wheel W = 19# (residues surviving all p<=19 conditions; valid for n > 19^2)
   - divisibility k%q==0 tested as k*inv(q) <= (2^64-1)/q  (q odd), k&1 for q=2
   - floor(n/p) by double reciprocal + correction (n < 2^52)
   usage: ./direct2 LO HI   (LO >= W) */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <omp.h>
static uint32_t *pr; static uint64_t *inv,*lim; static double *rp; static size_t np;
static inline int divides(uint64_t k,size_t j){ return j==0 ? !(k&1) : k*inv[j]<=lim[j]; }
static inline uint64_t fdiv(uint64_t n,size_t i){ uint64_t p=pr[i]; uint64_t k=(uint64_t)((double)n*rp[i]);
  while(k*p>n) k--; while((k+1)*p<=n) k++; return k; }
static int test_from(uint64_t n,size_t start){
  for(size_t i=start;i<np;i++){ uint64_t p=pr[i]; if(p*p>=n) return 1;
    if(divides(n,i)) continue; uint64_t k=fdiv(n,i); int ok=0;
    for(size_t j=0;j<i;j++){ uint64_t q=pr[j]; if(q*q>k) break; if(divides(k,j)){ok=1;break;} }
    if(!ok) return 0; }
  fprintf(stderr,"prime table too small\n"); exit(1); }
int main(int argc,char**argv){
  uint64_t LO=strtoull(argv[1],0,10), HI=strtoull(argv[2],0,10);
  if(HI> (1ULL<<52)){fprintf(stderr,"HI too big\n");return 1;}
  uint64_t R=(uint64_t)sqrtl((long double)HI)+10; char*c=calloc(R+1,1); pr=malloc(4*(R+1));
  for(uint64_t i=2;i<=R;i++) if(!c[i]){pr[np++]=i; for(uint64_t j=i*i;j<=R;j+=i)c[j]=1;}
  inv=malloc(8*np); lim=malloc(8*np); rp=malloc(8*np);
  for(size_t i=0;i<np;i++){ uint64_t p=pr[i], x=p; if(p&1){ for(int t=0;t<6;t++) x*=2-p*x; } /* Newton inverse mod 2^64 */
    inv[i]=x; lim[i]=UINT64_MAX/p; rp[i]=1.0/(double)p; }
  /* build wheel by lifting: residues mod p# surviving conditions for primes <= p */
  uint64_t W=1; size_t nr=1; uint64_t *res=malloc(8); res[0]=0; int K0=getenv("K0")?atoi(getenv("K0")):9; /* default 2..23 */
  for(int i=0;i<K0;i++){ uint64_t p=pr[i]; uint64_t W2=W*p; uint64_t *r2=malloc(8*nr*p); size_t m=0;
    for(size_t t=0;t<nr;t++) for(uint64_t s=0;s<p;s++){ uint64_t a=res[t]+s*W; uint64_t n=W2*1000+a;
      /* test condition at prime index i only (earlier ones depend only on a mod W) */
      int ok=1; if(!divides(n,i)){ uint64_t k=n/p; ok=0; for(int j=0;j<i;j++) if(divides(k,j)){ok=1;break;} }
      if(ok) r2[m++]=a; }
    free(res); res=r2; nr=m; W=W2; }
  /* sort residues */
  int cmp(const void*a,const void*b){ uint64_t x=*(uint64_t*)a,y=*(uint64_t*)b; return x<y?-1:x>y; }
  qsort(res,nr,8,cmp);
  fprintf(stderr,"W=%lu survivors=%zu (%.5f)\n",W,nr,(double)nr/W);
  uint64_t b0=LO/W, b1=(HI+W-1)/W; long hits=0;
  #pragma omp parallel for schedule(dynamic,1) reduction(+:hits)
  for(uint64_t b=b0;b<b1;b++){
    for(size_t t=0;t<nr;t++){ uint64_t n=b*W+res[t]; if(n<LO||n>=HI) continue;
      if(test_from(n,K0)){
        #pragma omp critical
        { printf("%lu\n",n); fflush(stdout);} hits++; } } }
  fprintf(stderr,"hits=%ld\n",hits);
}
