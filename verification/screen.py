from base import above,strip,five,four,signed,gcd,key
from collections import Counter
C=Counter(); G={}
def row(p,r):
 C['all']+=1
 if above(p):C['above']+=1;return
 f=strip(p)
 if f==[1]: C['one']+=1;return
 C['left']+=1
 G.setdefault(key(f),[]).append(r)
for d in range(3,24):
 for e in range(1,(d+1)//2):
  if gcd(d,e)==1:
   for a in (-3,-2,2,3):
    for s in [1,-1]:row(four(d,e,a,s),('four',d,e,a,s))
for n in range(2,33):
 for j in range(1,n):
  if gcd(n,j)==1:
   for a in signed(4):
    for b in signed(7):
     if n<19 or abs(a*b)==1:row(five(n,j,a,b),(n,j,a,b))
print(C,len(G))
from flint import ctx,fmpz_poly,arb
ctx.prec=140
for f,R in G.items():
 M=arb(1);k=0
 for z,e in fmpz_poly(list(f)).complex_roots():
  if abs(z)>1:M*=abs(z)**e;k+=e
  elif not abs(z)<1:M*=abs(z).union(arb(1))**e
 assert M>1 and (M*1000<1249 or M*1000>1249)
 print(M,k,R)
from fractions import Fraction as Q
from math import factorial
assert __debug__
assert C==Counter(all=12880,above=12820,one=26,left=34)
assert len(G)==15
assert Q(574,100)**2<33 and Q(1461,1000)**2>Q(32,15)
assert 4*Q(262,100)*Q(1461,1000)/(Q(314,100)*33*Q(574,100))+Q(2,33**3)<Q(26,1000)
assert sum(Q(17,76)**i/factorial(i) for i in range(6))>Q(5,4)
assert Q(17,76)<Q(224,1000)
intervals=[]
for f in G:
 M=arb(1)
 for z,e in fmpz_poly(list(f)).complex_roots():
  if abs(z)>1:M*=abs(z)**e
  elif not abs(z)<1:M*=abs(z).union(arb(1))**e
 assert M>1 and M*1000<1249
 assert all(M<v or M>v for v in intervals)
 intervals.append(M)
print('PASS 15 disjoint enclosures and cutoff margins')
