"""Five terms. Exact finite proof, Python 3.10+. No floating point or network.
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
    return 1000**h, (1250**h)<<d


def above(f):
    for u in range(1,15):
        f = power_two(f)
        den, num = benchmark(len(f)-1,1<<u)
        if sum(map(abs,f))*den > num:
            return True
    return False


def key(f):
    require(len(f)%2==1 and f[-1]==1,"even degree")
    return min(tuple(f),tuple(v*(-1)**i for i,v in enumerate(f)))
def signed(h):
    return [x for x in range(-h,h+1) if x]
