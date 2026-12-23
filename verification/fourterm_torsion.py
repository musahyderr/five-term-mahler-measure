"""Direct check of the four-term torsion claims: for x^d + a x^(d-e) + s a x^e + s with |a| in {2,3},
cyclotomic factors have order dividing 6, Phi_3 and Phi_6 are simple, Phi_1 and Phi_2 have multiplicity
<= 3; hence at most 10 torsion degrees.  Usage: python fourterm_torsion.py DMAX"""
import sys
from math import gcd
from flint import fmpz_poly
worst = (0, None); bad = []; hist = {}
for d in range(3, int(sys.argv[1]) + 1):
    for e in range(1, d):
        if 2 * e >= d or gcd(d, e) != 1:
            continue
        for a in (-3, -2, 2, 3):
            for s in (1, -1):
                c = [0] * (d + 1); c[d] = 1; c[d - e] = a; c[e] = s * a; c[0] = s
                loss = 0
                for f, m in fmpz_poly(c).factor()[1]:
                    o = f.is_cyclotomic()
                    if o:
                        loss += f.degree() * m
                        if 6 % o or (o > 2 and m > 1) or m > 3:
                            bad.append((d, e, a, s, o, m))
                hist[loss] = hist.get(loss, 0) + 1
                if loss > worst[0]:
                    worst = (loss, (d, e, a, s))
print('four-term d <= %s: torsion-degree histogram %s, worst %s' % (sys.argv[1], dict(sorted(hist.items())), worst))
print('violations of order | 6 / simplicity / multiplicity <= 3:', bad[:10] or 'none')
