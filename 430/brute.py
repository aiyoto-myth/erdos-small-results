# Brute force straight from the Lean definition: terms n = {m in (1,n): all prime factors p of m satisfy n-m < p}
# n is "all-prime" iff every m in terms n is prime.
import sys
def pf(m):
    s=set();d=2
    while d*d<=m:
        while m%d==0: s.add(d); m//=d
        d+=1
    if m>1: s.add(m)
    return s
def isprime(m): return m>1 and pf(m)=={m}
N=int(sys.argv[1])
out=[]
for n in range(2,N+1):
    terms=[m for m in range(2,n) if all(n-m<p for p in pf(m))]
    if all(isprime(m) for m in terms): out.append(n)
print(out)
