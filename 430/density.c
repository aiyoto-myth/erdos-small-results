/* Exact relative density rho_p = |S_p| / phi(p#) of residues mod p# that pass the
   Erdos-430 conditions for all primes <= p (S_p, see REPORT.md), via the lifting identity
   |S_{p'}| = sum_{a in S_p} (p' - C(a)),  C(a) = #{1<=r<=p'-1 : gcd(a-r, p#)=1}.
   Also checks the identity against brute-force recomputation of S_{p'} for small p. */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
static const int P[]={2,3,5,7,11,13,17,19,23,29,31};
static int coprime(int64_t x,int K){ for(int i=0;i<K;i++) if(((x%P[i])+P[i])%P[i]==0) return 0; return 1; }
/* condition at prime index i for residue a (as integer, any lift): ok? */
static int cond(uint64_t a,int i){ uint64_t p=P[i]; uint64_t n=a+1000ULL*3234846615ULL; /* big lift, n mod p# == a mod p# for p<=29 */
  if(n%p==0) return 1; uint64_t k=n/p; for(int j=0;j<i;j++) if(k%P[j]==0) return 1; return 0; }
int main(){
  uint64_t W=1, phi=1; size_t nr=1; uint64_t*res=malloc(8); res[0]=0;
  for(int i=0;i<9;i++){ /* build S up to 23# by brute lifting */
    uint64_t p=P[i], W2=W*p; uint64_t*r2=malloc(8*nr*p); size_t m=0; long double predicted=0;
    for(size_t t=0;t<nr;t++){ if(i>0){ int C=0; for(int r=1;r<=(int)p-1;r++) C+=coprime((int64_t)res[t]-r,i); predicted+=p-C; }
      for(uint64_t s=0;s<p;s++){ uint64_t a=res[t]+s*W; if(cond(a,i)) r2[m++]=a; } }
    free(res); res=r2; nr=m; W=W2; phi*=(p-1);
    printf("p=%2lu  |S_p|=%10zu  phi(p#)=%11lu  rho=%.5f  abs.density=%.5f %s\n",p,nr,phi,(double)nr/phi,(double)nr/W,
      i>0 ? ((uint64_t)predicted==nr?"(lift identity ok)":"(LIFT MISMATCH)") : "");
  }
  /* p'=29 by the identity only */
  { uint64_t p=29; long double tot=0; for(size_t t=0;t<nr;t++){ int C=0; for(int r=1;r<=28;r++) C+=coprime((int64_t)res[t]-r,9); tot+=p-C; }
    phi*=28; printf("p=29  |S_p|=%10.0Lf  phi(p#)=%11lu  rho=%.5f  (from identity)\n",tot,phi,(double)(tot/phi)); }
}
