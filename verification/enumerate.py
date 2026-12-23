"""Independent enumeration of the finite ranges for the five-term problem.

Written independently of check.py and screen.py.  Cases (Section 2 of the paper):
  four terms:  x^d + a x^(d-e) + s a x^e + s,  s = +-1, 0 < 2e < d, gcd(d,e) = 1, 1 <= |a| <= 3, d <= DMAX
  five terms:  x^(2n) + a(x^(n+j) + x^(n-j)) + b x^n + 1,  0 < j < n, gcd(n,j) = 1,
               1 <= |a| <= 4, 1 <= |b| <= 7;  n <= NUNIT when |a| = |b| = 1, n <= NOTHER otherwise.
Usage: python enumerate.py T_num T_den [DMAX NUNIT NOTHER]   (defaults 21 23 11).
Method (different from root squaring): exact factorisation over Z (FLINT), exact
cyclotomic test per irreducible factor, Arb root enclosures of each noncyclotomic factor, measure as a
certified ball; precision is raised until every measure is separated from 1 and from the threshold.
Measures are grouped by the exact noncyclotomic part, normalised by maximal deflation f(x) = g(x^k)
and the sign twist x -> -x (both preserve the measure).  Distinct groups are reported with their balls.

Usage: python enumerate.py THRESHOLD_NUM THRESHOLD_DEN [DMAX NUNIT NOTHER]
"""
import sys, time
from math import gcd
from flint import fmpz_poly, arb, ctx

ctx.prec = 128


def five(n, j, a, b):
    c = [0] * (2 * n + 1)
    c[0] = c[2 * n] = 1
    c[n - j] += a; c[n + j] += a; c[n] += b
    return fmpz_poly(c)


def four(d, e, a, s):
    c = [0] * (d + 1)
    c[d] = 1; c[d - e] = a; c[e] = s * a; c[0] = s
    return fmpz_poly(c)


def deflate(f):
    c = [int(x) for x in f.coeffs()]
    g = 0
    for i, x in enumerate(c):
        if x:
            g = gcd(g, i)
    if g > 1:
        c = c[::g]
    return c


def canon(f):
    c = deflate(f)
    tw = [x * (-1) ** i for i, x in enumerate(c)]
    if tw[-1] < 0:
        tw = [-x for x in tw]
    return tuple(min(c, tw))


def measure(P, prec=128):
    """Return (ball for M, key of the noncyclotomic part, number of exterior roots)."""
    old = ctx.prec
    ctx.prec = prec
    try:
        c0, facs = P.factor()
        M = arb(abs(int(c0)))
        key = []
        ext = 0
        for f, e in facs:
            if f.degree() == 1 and int(f.coeffs()[0]) == 0:
                continue                     # monomial factor
            if f.is_cyclotomic():
                continue
            lead = abs(int(f.coeffs()[-1]))
            mf = arb(lead)
            for r, mu in f.complex_roots():
                ar = abs(r)
                if ar > 1:
                    mf *= ar; ext += e
                elif not (ar < 1):
                    # ball contains modulus 1 and f is not cyclotomic: Kronecker says a noncyclotomic
                    # integer polynomial can still have unimodular roots (Salem); max(1,|r|) is in [1, |r|.upper]
                    mf *= arb(1).union(ar)
            M *= mf ** e
            key.append((canon(f), e))
        return M, tuple(sorted(key)), ext
    finally:
        ctx.prec = old


def classify(P, thr):
    for prec in (128, 256, 512, 1024):
        M, key, ext = measure(P, prec)
        if not key:
            return 'one', M, key, ext
        if M > thr:
            return 'above', M, key, ext
        if M < thr and M > 1:
            return 'below', M, key, ext
    return 'UNRESOLVED', M, key, ext


def low_priority():
    import os
    if os.name == 'nt':
        import ctypes
        from ctypes import wintypes
        k = ctypes.windll.kernel32
        k.GetCurrentProcess.restype = wintypes.HANDLE
        k.SetPriorityClass.argtypes = (wintypes.HANDLE, wintypes.DWORD)
        k.SetPriorityClass(k.GetCurrentProcess(), 0x40)


def main():
    low_priority()
    num, den = int(sys.argv[1]), int(sys.argv[2])
    DMAX, NUNIT, NOTHER = (int(x) for x in sys.argv[3:6]) if len(sys.argv) > 5 else (21, 23, 11)
    thr = arb(num) / den
    t = time.time()
    counts = {}
    hits = []
    def take(label, P):
        cls, M, key, ext = classify(P, thr)
        counts[(label[0], cls)] = counts.get((label[0], cls), 0) + 1
        if cls in ('below', 'UNRESOLVED'):
            hits.append((label, cls, M, key, ext))
    for d in range(3, DMAX + 1):
        for e in range(1, d):
            if 2 * e >= d or gcd(d, e) != 1:
                continue
            for a in (-3, -2, -1, 1, 2, 3):
                for s in (1, -1):
                    take(('4', d, e, a, s), four(d, e, a, s))
    for n in range(2, max(NUNIT, NOTHER) + 1):
        for j in range(1, n):
            if gcd(n, j) != 1:
                continue
            for a in (-4, -3, -2, -1, 1, 2, 3, 4):
                for b in range(-7, 8):
                    if b == 0:
                        continue
                    unit = abs(a) == 1 and abs(b) == 1
                    if (unit and n > NUNIT) or (not unit and n > NOTHER):
                        continue
                    take(('5', n, j, a, b), five(n, j, a, b))
    print('threshold %d/%d  ranges: four d<=%d, unit n<=%d, other n<=%d  (%.0fs)' % (num, den, DMAX, NUNIT, NOTHER, time.time() - t))
    for k in sorted(counts):
        print('  %s-term %-10s %d' % (k[0], k[1], counts[k]))
    groups = {}
    for label, cls, M, key, ext in hits:
        groups.setdefault(key, []).append((label, cls, M, ext))
    order = sorted(groups.items(), key=lambda kv: kv[1][0][2].mid())
    print('distinct noncyclotomic parts below threshold: %d' % len(order))
    for key, rows in order:
        M = rows[0][2]
        print('  M in [%s, %s]  exterior roots %d  rows %d' % (M.lower().str(12, radius=False), M.upper().str(12, radius=False), rows[0][3], len(rows)))
        print('     core', [k for k in key])
        for label, cls, M2, ext in rows:
            print('     ', label, cls)
    # are the distinct groups' balls pairwise disjoint?
    balls = [rows[0][2] for key, rows in order]
    clash = [(i, i + 1) for i in range(len(balls) - 1) if balls[i].overlaps(balls[i + 1])]
    print('overlapping neighbouring groups (equality not decided):', clash)


if __name__ == '__main__':
    main()
