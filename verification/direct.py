"""Independent dense check of every reduced input. Python 3 and python-flint 0.9.
No dependence on search history, auxiliary bounds or generated exception lists."""
from flint import arb, ctx, fmpz_poly as P
from math import gcd
from collections import Counter
ctx.prec=128
x=P([0,1])
L=x**10+x**9-x**7-x**6-x**5-x**4-x**3+x+1
reps={
117628081:[(6,1,-1,-1),(7,4,-1,-1)],
120002652:[(10,9,-1,-1)],
120261674:[(7,5,-1,-1)],
121639166:[(5,1,-1,-1),(9,8,-1,-1)],
122427890:[(9,1,1,-1)],
122550342:[(11,7,1,-1)],
122778555:[(9,2,-1,1)]}
def check(cond,label):
    if not cond:raise ArithmeticError(str(label))
def twist(t):
    n,j,a,b=t
    return (n,j,a*(-1)**(n+j),b*(-1)**n)
def norm(P0):
    y=tuple(int(c) for c in P0)
    return min(y,tuple(c*(-1)**i for i,c in enumerate(y)))
def core(p):
    u,fs=p.factor()
    v=P([int(u)])
    c=P([1])
    for f,m in fs:
        v*=f**m
        t=int(f.is_cyclotomic())
        if t:check((x**t-1)%f==P([]),'division')
        else:c*=f**m
    check(v==p,'refactor')
    return c
def enclose(p):
    roots=p.complex_roots()
    check(sum(m for z,m in roots)==p.degree(),'degree')
    v=arb(1)
    for z,m in roots:
        a=abs(z)
        if a>1:v*=a**m
        elif not a<1:v*=a.union(arb(1))**m
    return v
def main():
    predicted={t:v for v,group in reps.items() for row in group for t in (row,twist(row))}
    check(len(predicted)==18,'duplicate')
    check((x**2-x+1)*L==x**12-x**7-x**6-x**5+1,'equality')
    got={}; cores={}; counts=Counter(); bins=Counter()
    for n in range(2,24):
        for j in range(1,n):
            if gcd(n,j)!=1:continue
            for a in range(-4,5):
                for b in range(-7,8):
                    if a*b==0 or (abs(a*b)>1 and n>=12):continue
                    t=n,j,a,b
                    p=(x**n+1)**2+(b-2)*x**n+a*x**(n-j)*(1+x**(2*j))
                    v=enclose(p)
                    counts['unit' if abs(a*b)==1 else 'extra']+=1
                    if 100*v>123:
                        counts['above']+=1
                        continue
                    c=core(p)
                    if c==P([1]):
                        counts['torsion']+=1
                        continue
                    check(1<v and 100*v<123,('unresolved',t,v))
                    z=int((v*10**8).lower().floor().unique_fmpz())
                    check(z<10**8*v and 10**8*v<z+1,(v,t,z))
                    got[t]=z
                    check(cores.setdefault(z,norm(c))==norm(c),'unequal cores')
                    bins[z]+=1
    check(counts==Counter(unit=684,extra=4428,above=5074,torsion=20),counts)
    check(got==predicted and cores[min(cores)]==norm(L),'classification')
    print('PASS direct balls, all rows',dict(counts))
    print('PASS intervals and cores',sorted(bins.items()))
    print('PASS 18 signed rows in nine pairs, minimum attained by Lehmer core')
if __name__=='__main__':main()
