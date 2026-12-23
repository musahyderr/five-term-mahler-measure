"""For a threshold T, the smallest cutoffs at which the paper's large-degree bounds certify log M > log T
(Arb balls; J is replaced by the proved lower bound of Lemma 5, never by its numerical value), and the
coefficient caps.  Usage: python cutoffs.py T_num/T_den ..."""
import sys
from flint import arb, acb, ctx
ctx.prec = 200


def cut(num, den):
    T = arb(num) / den
    lT = T.log()
    Jlow = arb(1) / 4 + arb(3) / 4096 - arb(1) / 6144 - arb(9) / (24 * 128 * 256)
    K = 4 * acb(arb(3) / 2).zeta().real / (arb.pi() * (arb(15) / 32).sqrt())
    unit = next(n for n in range(2, 10 ** 4) if Jlow - K / arb(n) ** 1.5 - arb(2) / arb(n) ** 3 > lT)
    other = next(n for n in range(12, 10 ** 4) if arb(2 * n - 4) / (8 * n) > lT and arb(2) / 5 * (2 * n - 6) / (2 * n) > lT)
    four = next(d for d in range(22, 10 ** 4) if arb(2) / 5 * (d - 10) / d > lT)
    # Largest integer strictly below k*T.  For T = 5/4 this uses M < 5/4 (Lemma 4: M(P)^2 is an
    # integer, so M(P) != 5/4); for the other thresholds used, k*T is not an integer.
    def cap(k):
        c = int((k * T).floor().unique_fmpz())
        return c - 1 if k * num == c * den else c
    caps = {'trinomial |a| <=': cap(2), 'four |a| <=': cap(3), 'five |a| <=': cap(4), 'five |b| <=': cap(6)}
    print('T = %d/%d: unit n >= %d, |ab| > 1 n >= %d, four-term d >= %d; caps %s; Smyth margin %s' % (
        num, den, unit, other, four, caps, T < arb('1.3247')))
    print('   finite ranges to enumerate: unit n <= %d, other n <= %d, four-term d <= %d' % (unit - 1, other - 1, four - 1))


for a in sys.argv[1:]:
    n, d = a.split('/')
    cut(int(n), int(d))
