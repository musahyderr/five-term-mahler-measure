"""Independent checks of the constants and the torsion inventory.

1. Torsion inventory by exact arithmetic in Z[sqrt 3]: for each residue pair (n0, j0) mod 12 with
   gcd(n0, j0, 12) = 1 and each (a, b), |a| <= 4, |b| <= 7, |ab| > 1, count the twelfth roots of unity z
   with z^n + z^-n + a(z^j + z^-j) + b = 0, counting z = +-1 twice.
2. The same loss measured directly on actual polynomials, 12 <= n <= NMAX, by FLINT factorisation:
   cyclotomic degree, the orders of the cyclotomic factors and their multiplicities.
3. Constants of the analytic section and the resultant tests (Arb balls).
"""
import sys
from math import gcd, comb
from flint import arb, acb, fmpz_poly, ctx

ctx.prec = 200

# 2cos(pi m / 6) = r + s sqrt3, m mod 12
TWOCOS = {0: (2, 0), 1: (0, 1), 2: (1, 0), 3: (0, 0), 4: (-1, 0), 5: (0, -1),
          6: (-2, 0), 7: (0, -1), 8: (-1, 0), 9: (0, 0), 10: (1, 0), 11: (0, 1)}


def inventory():
    hist = {}
    worst_by_parity = {}
    examples = {}
    pairs = [(n0, j0) for n0 in range(12) for j0 in range(12) if gcd(gcd(n0, j0), 12) == 1]
    coef = [(a, b) for a in range(-4, 5) for b in range(-7, 8) if a and b and abs(a * b) > 1]
    for n0, j0 in pairs:
        for a, b in coef:
            loss = 0
            for k in range(12):                 # z = exp(2 pi i k / 12), angle of z^n = pi k n / 6
                X = TWOCOS[(k * n0) % 12]
                Y = TWOCOS[(k * j0) % 12]
                if X[0] + a * Y[0] + b == 0 and X[1] + a * Y[1] == 0:
                    loss += 2 if k in (0, 6) else 1
            hist[loss] = hist.get(loss, 0) + 1
            par = ('even a' if a % 2 == 0 else 'odd a', 'even b' if b % 2 == 0 else 'odd b')
            worst_by_parity[par] = max(worst_by_parity.get(par, 0), loss)
            if loss >= 5:
                examples.setdefault(loss, []).append((n0, j0, a, b))
    print('1. residue pairs %d, coefficient pairs %d' % (len(pairs), len(coef)))
    print('   loss histogram', dict(sorted(hist.items())))
    print('   worst loss by parity', worst_by_parity)
    print('   loss >= 5 examples', {k: v[:4] for k, v in examples.items()})


def direct(NMAX):
    worst = {}
    bad = []
    seen_pairs = set()
    for n in range(12, NMAX + 1):
        for j in range(1, n):
            if gcd(n, j) != 1:
                continue
            seen_pairs.add((n % 12, j % 12))
            for a in range(-4, 5):
                for b in range(-7, 8):
                    if not a or not b or abs(a * b) <= 1:
                        continue
                    c = [0] * (2 * n + 1); c[0] = c[2 * n] = 1; c[n - j] += a; c[n + j] += a; c[n] += b
                    _, facs = fmpz_poly(c).factor()
                    loss = 0
                    for f, e in facs:
                        o = f.is_cyclotomic()
                        if o:
                            loss += f.degree() * e
                            if 12 % o or (e > 1 and o > 2) or e > 2:
                                bad.append((n, j, a, b, o, e))
                    par = (a % 2 == 0, b % 2 == 0)
                    if loss > worst.get(par, (-1,))[0]:
                        worst[par] = (loss, (n, j, a, b))
    print('2. direct factorisation, 12 <= n <= %d: residue pairs covered %d' % (NMAX, len(seen_pairs)))
    print('   worst loss (a even?, b even?):', worst)
    print('   cyclotomic factors of order not dividing 12, or with forbidden multiplicity:', bad[:10] or 'none')


def constants():
    pi = arb.pi()
    c = pi / 3
    # J = (1/pi) int_0^c arcosh(1/2 + cos t) dt
    import math
    from scipy.integrate import quad
    Jf, Jerr = quad(lambda t: math.acosh(0.5 + math.cos(t)), 0, math.pi / 3, epsabs=1e-14, limit=200)
    J = arb(Jf / math.pi, 1e-12)              # numerical value (quad), radius 1e-12: not certified
    Jlow = arb(1) / 4 + arb(3) / 4096 - arb(1) / 6144 - arb(9) / (24 * 128 * 256)
    print('3. J = %s ; claimed lower bound %s ; holds: %s' % (J.str(15), Jlow.str(12), J > Jlow))
    gam = arb(15) / 32
    z32 = arb(3) / 2
    z32 = acb(z32).zeta().real
    for n in (24, 23, 22, 20):
        err = 4 * z32 / (pi * gam.sqrt() * arb(n) ** 1.5) + arb(2) / arb(n) ** 3
        print('   n = %d: error bound %s, J - bound %s, log 1.23 %s, log 1.231 %s' % (
            n, err.str(8), (J - err).str(8), arb('1.23').log().str(8), arb('1.231').log().str(8)))
    print('   zeta(3/2) = %s (< 2.62: %s); 1 + 1/sqrt8 + 2/sqrt(5/2) = %s' % (
        z32.str(10), z32 < arb('2.62'), (1 + 1 / arb(8).sqrt() + 2 / arb('2.5').sqrt()).str(10)))
    print('   5/24 = %s > log 1.231: %s' % ((arb(5) / 24).str(8), arb(5) / 24 > arb('1.231').log()))
    print('   130 log 2 = %s > 90: %s' % ((130 * arb(2).log()).str(10), 130 * arb(2).log() > 90))
    # H = prod (1 - z^k)^c_k
    H = fmpz_poly([1])
    for k, ck in ((2, 28), (4, 40), (6, 8), (8, 12)):
        H *= fmpz_poly([1] + [0] * (k - 1) + [-1]) ** ck
    L1 = sum(abs(int(x)) for x in H.coeffs())
    print('   H: degree %d, length %d, < 2^55: %s' % (H.degree(), L1, L1 < 2 ** 55))
    # sup of |H| on the circle, sampled (improvement check; needs certification to be used)
    import math
    best = 0.0
    N = 200000
    hc = [int(x) for x in H.coeffs()]
    for i in range(N + 1):
        t = math.pi * i / N
        # |H(e^it)| = prod |1 - e^{ikt}|^ck = prod (2|sin(kt/2)|)^ck
        v = sum(ck * math.log(2 * abs(math.sin(k * t / 2)) + 1e-300) for k, ck in ((2, 28), (4, 40), (6, 8), (8, 12)))
        best = max(best, v)
    print('   sampled log sup|H| = %.4f = %.2f log 2  (L1 gives %.2f log 2)' % (best, best / math.log(2), math.log(L1) / math.log(2)))
    print('   512/(25 sqrt5) = %s; log 5 / 4 = %s; log(3/2) = %s' % ((arb(512) / (25 * arb(5).sqrt())).str(8), (arb(5).log() / 4).str(8), (arb(3) / 2).log().str(8)))
    print('   four-term d = 22: (2/5)(12/22) = %s' % (arb(2) / 5 * 12 / 22).str(6))
    print('   caps at 1.231: 3M %s, 4M %s, 6M %s' % (3 * arb('1.231'), 4 * arb('1.231'), 6 * arb('1.231')))


if __name__ == '__main__':
    constants()
    inventory()
    direct(int(sys.argv[1]) if len(sys.argv) > 1 else 47)
