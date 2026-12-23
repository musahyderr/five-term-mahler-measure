"""Five terms. Exact finite proof with named regression pins (see mutations.py).
Python 3.10+, standard library only. No floating point or network.
Polynomial lists run from constant to leading. No external data is read.
"""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from math import gcd, comb, factorial
from functools import lru_cache


def require(test, tag):
    if not test:
        raise ValueError(tag)


def mul(f, g):
    h = [0]*(len(f)+len(g)-1)
    for i, a in enumerate(f):
        if a:
            for j, b in enumerate(g):
                h[i+j] += a*b
    return h


def divide(f, g):
    """Exact monic divisibility. Return None on any remainder."""
    if len(f) < len(g):
        return None
    a = list(f)
    h = [0]*(len(a)-len(g)+1)
    for i in reversed(range(len(h))):
        h[i] = u = a[i+len(g)-1]
        if u:
            for j, v in enumerate(g):
                a[i+j] -= u*v
    return None if any(a) else h


@lru_cache(None)
def phi(k):
    f = [-1]+[0]*(k-1)+[1]
    for j in range(1,k):
        if k%j == 0:
            f = divide(f,phi(j))
            require(f is not None, 'cyclotomic division')
    return tuple(f)


def strip(f):
    """Every removed factor is certified. No assertion about larger orders needed."""
    for k in range(1,61):
        while len(f)>1:
            g = divide(f,phi(k))
            if g is None:
                break
            f = g
    return f


def five(n,j,a,b):
    f = [1]+[0]*(2*n-1)+[1]
    f[n-j] = f[n+j] = a
    f[n] = b
    return f


def four(d,e,a,s):
    f = [s]+[0]*(d-1)+[1]
    f[d-e],f[e] = a,s*a
    return f


def power_two(f):
    """Replace every root by its square using (-1)^degree f(z)f(-z)."""
    a, b = f[::2],f[1::2]
    h = mul(a,a)
    k = mul(b,b)
    h += [0]*(len(f)-len(h))
    for i,c in enumerate(k):
        h[i+1] -= c
    if len(f)%2 == 0:
        h = [-c for c in h]
    require(h[-1] == 1 and len(h)==len(f),'squaring')
    return h


@lru_cache(None)
def benchmark(d,h):
    return 100**h, (123**h)<<d


def above(f):
    for u in range(1,15):
        f = power_two(f)
        den, num = benchmark(len(f)-1,1<<u)
        if sum(map(abs,f))*den > num:
            return True
    return False


def scaled(f,a,b):
    # b^degree f(a/b)
    v, p = f[-1], b
    for c in f[-2::-1]:
        v = v*a+c*p
        p *= b
    return v


def interval(f,lo):
    return scaled(f,lo,10**8)*scaled(f,lo+1,10**8)<0


def trace_changes(row):
    n,j,a,b = row
    # C_i = 128^i * 2 cos(i theta) at 2 cos(theta)=v/128
    seen = []
    for v in range(-255,256):
        C = [2,v]
        for i in range(2,n+1):
            C.append(v*C[-1]-128**2*C[-2])
        value = C[n]+a*C[j]*128**(n-j)+b*128**n
        if value:
            seen.append(value>0)
    return sum(u!=v for u,v in zip(seen,seen[1:]))


def pair_products(f):
    # Newton identities on all roots, then on the unordered pair products.
    d = len(f)-1
    D = d*(d-1)//2
    a = f[::-1]
    s = [d]
    for k in range(1,2*D+1):
        v = k*a[k] if k<=d else 0
        s.append(-v-sum(a[j]*s[k-j] for j in range(1,min(d,k-1)+1)))
    t = [0]
    for k in range(1,D+1):
        q,r = divmod(s[k]**2-s[2*k],2)
        require(not r,'pair trace')
        t.append(q)
    c = [1]
    for k in range(1,D+1):
        q,r = divmod(-sum(c[k-j]*t[j] for j in range(1,k+1)),k)
        require(not r,'Newton integrality')
        c.append(q)
    return c[::-1]


def certify_bin(row,lo,kind):
    f = five(*row)
    require(100000000<lo and lo+1<123000000,'bin')
    if kind == 1:
        require(trace_changes(row)==row[0]-1 and interval(f,lo),'real enclosure')
    else:
        # No real roots with |x|>=1. Reciprocity rules out the rest.
        for s in (-1,1):
            for k in range(len(f)):
                require(sum(v*s**j*comb(j,k) for j,v in enumerate(f) if j>=k)>0,'ray')
        require(trace_changes(row)==row[0]-2,'circle count')
        require(interval(pair_products(f),lo),'pair enclosure')
        # M(f) <= ||f_[256]||_1^(1/256) < 7/5. A product of
        # one exterior root and one unit has modulus < 6/5.
        for _ in range(8):
            f = power_two(f)
        require(5**256*sum(map(abs,f)) < 7**256 and lo>120000000,'separation')


def key(f):
    require(len(f)%2==1 and f[-1]==1,'even degree')
    return min(tuple(f),tuple(v*(-1)**i for i,v in enumerate(f)))


LEHMER = [1,1,0,-1,-1,-1,-1,-1,0,1,1]
BINS = [(117628081,(6,1,-1,-1),1),(120002652,(10,9,-1,-1),1),
        (120261674,(7,5,-1,-1),1),(121639166,(5,1,-1,-1),1),
        (122427890,(9,1,1,-1),2),(122550342,(11,7,1,-1),2),
        (122778555,(9,2,-1,1),2)]


def inventory():
    groups = {}
    for lo,row,kind in BINS:
        certify_bin(row,lo,kind)
        groups[key(strip(five(*row)))] = lo
    require(key(LEHMER) in groups,'lehmer key')
    require(len(groups)==7 and groups[key(LEHMER)]==117628081,'minimum')
    require(mul(LEHMER,[1,-1,1])==five(6,1,-1,-1),'witness')
    return groups


def residual(f,groups):
    f = strip(f)
    if f == [1]:
        return 'one'
    if scaled(f,123,100)<0:
        return 'above'  # monic, real root above 123/100
    twist = [a*(-1)**i for i,a in enumerate(f)]
    if len(f)%2==1 and scaled(twist,123,100)<0:
        return 'above'
    k = key(f)
    require(k in groups,('unresolved',f))
    return groups[k]


def signed(h):
    return [x for x in range(-h,h+1) if x]


def residues():
    losses = Counter()
    heavy = []
    for n in range(12):
        for j in range(12):
            if gcd(n,j,12)!=1:
                continue
            for a in signed(4):
                for b in signed(7):
                    if abs(a*b)==1:
                        continue
                    f = [0]*12
                    for i,c in ((n,1),(-n,1),(j,a),(-j,a),(0,b)):
                        f[i%12]+=c
                    loss = sum((len(phi(k))-1)*(1+(k<=2)) for k in (1,2,3,4,6,12)
                               if divide(f,phi(k)) is not None)
                    require(loss<=4 or (loss==6 and a%2==b%2==0),'loss')
                    losses[loss]+=1
                    if loss>4:
                        heavy.append((n,j,a,b,loss))
    require(losses=={0:7768,2:2360,4:232,6:8},'loss histogram')
    # Every residue row with loss above 4 has loss exactly 6 and a, b both even.
    require(len(heavy)==8 and all(l==6 and a%2==0 and b%2==0 for n,j,a,b,l in heavy),'loss6 parity')
    print('Loss-6 residue rows (n,j,a,b) mod 12',[r[:4] for r in heavy])
    print('Torsion loss frequencies',sorted(losses.items()))


def constants():
    H = [1]
    w = 0
    for i,e in [(2,28),(4,40),(6,8),(8,12)]:
        h = [0]*(i*e+1)
        for k in range(e+1):
            h[k*i]=(-1)**k*comb(e,k)
        H = mul(H,h)
        w+=e*(i&-i).bit_length()
    L = sum(map(abs,H))
    require((len(H)-1,w,L)==(360,240,33588278610921592) and L<2**55,'H')
    def loglow(u):
        z=(u-1)/(u+1)
        return 2*sum(z**(2*k+1)/(2*k+1) for k in range(10))
    require(loglow(Q(5))>Q(8,5) and loglow(Q(3,2))>Q(2,5),'one test')
    require(130*loglow(Q(2))>90,'double test')
    require(sum(Q(208,1000)**j/factorial(j) for j in range(5))>Q(123,100),'threshold')
    require(sum(Q(208,1000)**j/factorial(j) for j in range(5))-Q(123,100)>0,'threshold pin')
    require(Q(3,4096)>Q(1,6144)+Q(9,24*128*256),'J')
    require(Q(2*2*32,15)<Q(2922,1000)**2,'curvature')
    require(Q(1000,2828)+Q(2000,1581)<Q(162,100),'zeta')
    require(Q(489,100)**2<24 and Q(2828,1000)**2<8 and Q(1581,1000)**2<Q(5,2),'rounding')
    require(4*Q(262,100)*Q(1461,1000)/Q(314,100)/24/Q(489,100)+Q(2,24**3)<Q(42,1000),'tail')
    print('Rational margins and auxiliary length',L)


def threshold_pins(groups):
    # Graeffe benchmark is exactly (100/123)^h.
    require(benchmark(0,1)==(100,123) and benchmark(3,2)==(10000,15129*8),'graeffe threshold')
    # Bin guard rejects a bin starting at 1.23.
    try:
        certify_bin((6,1,-1,-1),123*10**6,1)
        tag = None
    except ValueError as e:
        tag = e.args[0]
    require(tag=='bin','bin threshold')
    # Real-root test: x^4-x-1 (root 1.2207) must not be certified above 1.23;
    # x^6-x^5+x^2-x-1 (no cyclotomic factor, real root in (1.23,1.24)) must be, also after x -> -x.
    A = [-1,-1,0,0,1]
    B = [-1,-1,1,0,0,-1,1]
    neg = lambda f: [c*(-1)**i for i,c in enumerate(f)]
    for f,expect in ((A,'unresolved'),(neg(A),'unresolved'),(B,'above'),(neg(B),'above')):
        try:
            got = residual(f,groups)
        except ValueError as e:
            got = e.args[0][0] if isinstance(e.args[0],tuple) else e.args[0]
        require(got==expect,'residual threshold')


def run():
    constants()
    residues()
    require(power_two([-2,1])==[-4,1] and pair_products([6,-5,1])==[-6,1],'controls')
    groups=inventory()
    threshold_pins(groups)
    counts=Counter()
    low=defaultdict(list)
    for d in range(3,22):
        for e in range(1,(d+1)//2):
            if gcd(d,e)!=1:
                continue
            for a in (-3,-2,2,3):
                for s in (-1,1):
                    f=four(d,e,a,s)
                    if above(f):
                        counts['four above']+=1
                    else:
                        require(strip(f)==[1],('four unresolved',d,e,a,s))
                        counts['four one']+=1
    for n in range(2,24):
        for j in range(1,n):
            if gcd(n,j)!=1:
                continue
            for a in signed(4):
                for b in signed(7):
                    unit=abs(a*b)==1
                    if n>=12 and not unit:
                        continue
                    f=five(n,j,a,b)
                    counts['unit' if unit else 'other']+=1
                    answer='above' if above(f) else residual(f,groups)
                    if type(answer)==int:
                        low[answer].append((n,j,a,b))
                    else:
                        counts['five '+answer]+=1
    print('Counts',sorted(counts.items()))
    for lo in sorted(low):
        print(lo,'< 10^8 M <',lo+1,sorted(low[lo]))
    require(counts['four above']==546 and counts['four one']==6,'four inventory')
    require(counts['unit']==684 and counts['other']==4428,'inventory')
    require(counts['five above']==5074 and counts['five one']==20,'classification')
    require(sorted(low)==[a for a,b,c in BINS] and [len(low[x]) for x in sorted(low)]==[4,2,2,4,2,2,2],'bins')
    print('PASS finite arithmetic only. Analytic and modular implications are in the proof.')

if __name__=='__main__':
    run()
