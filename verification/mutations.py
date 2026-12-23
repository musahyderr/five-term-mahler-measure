"""Regression for 24 deliberate corruptions, applied to check.py (argv[1]).
Each must be rejected by a named require() tag, except the documented equivalent
mutations, which must leave the stdout of run() byte-identical. Stdlib only."""
import sys
from contextlib import redirect_stdout
from io import StringIO
src = open(sys.argv[1], encoding='utf-8').read()
cases = [
 # signs
 ('sign: Lehmer coefficient', 'LEHMER = [1,1,0,-1,-1,-1,-1,-1,0,1,1]', 'LEHMER = [1,1,0,-1,-1,1,-1,-1,0,1,1]'),
 ('sign: BINS row b', '(117628081,(6,1,-1,-1),1)', '(117628081,(6,1,-1,1),1)'),
 ('sign: BINS row a (equivalent row)', '(117628081,(6,1,-1,-1),1)', '(117628081,(6,1,1,-1),1)'),
 ('sign: middle coefficient in five()', '    f[n] = b\n', '    f[n] = -b\n'),
 ('sign: Graeffe step', '        h[i+1] -= c', '        h[i+1] += c'),
 ('sign: four-term reciprocity sign', '            for s in (-1,1):\n                    f=four', '            for s in (1,):\n                    f=four'),
 ('sign: twist in residual()', 'twist = [a*(-1)**i for i,a in enumerate(f)]', 'twist = [a for i,a in enumerate(f)]'),
 # thresholds
 ('threshold 1.23->1.24 everywhere', None, None),
 ('threshold 1.23->1.22 everywhere', None, None),
 ('threshold 1.23->1.24 in above() only', 'return 100**h, (123**h)<<d', 'return 100**h, (124**h)<<d'),
 ('threshold 1.23->1.22 in above() only', 'return 100**h, (123**h)<<d', 'return 100**h, (122**h)<<d'),
 ('threshold 1.23->1.24 in residual() only', '    if scaled(f,123,100)<0:', '    if scaled(f,124,100)<0:'),
 ('threshold 1.23->1.22 in residual() only', '    if scaled(f,123,100)<0:', '    if scaled(f,122,100)<0:'),
 ('threshold 1.23->1.24 in constants() only', '>Q(123,100),\'threshold\'', '>Q(124,100),\'threshold\''),
 ('threshold 1.23->1.22 in constants() only', '>Q(123,100),\'threshold\'', '>Q(122,100),\'threshold\''),
 ('threshold 1.23->1.24 in bin guard only', 'lo+1<123000000', 'lo+1<124000000'),
 ('threshold 1.23->1.22 in bin guard only', 'lo+1<123000000', 'lo+1<122000000'),
 # torsion residue inventory (96 x 108)
 ('residue: modulus 12 -> 11 in folding', '                        f[i%12]+=c', '                        f[i%11]+=c'),
 ('residue: one term folded with wrong sign', 'for i,c in ((n,1),(-n,1),(j,a),(-j,a),(0,b)):', 'for i,c in ((n,1),(-n,1),(j,a),(j,a),(0,b)):'),
 ('residue: skip pairs with gcd(n,j)>1 instead of gcd(n,j,12)>1', 'if gcd(n,j,12)!=1:', 'if gcd(n,j)!=1:'),
 ('residue: drop b=+-7', '                for b in signed(7):\n                    if abs(a*b)==1:\n                        continue\n                    f = [0]*12', '                for b in signed(6):\n                    if abs(a*b)==1:\n                        continue\n                    f = [0]*12'),
 ('residue: phi(12) weight doubled', '*(1+(k<=2))', '*(1+(k<=3))'),
 ('residue: loss bound relaxed', 'loss<=4 or (loss==6 and a%2==b%2==0)', 'loss<=6'),
 ('residue: histogram entry', '{0:7768,2:2360,4:232,6:8}', '{0:7768,2:2360,4:233,6:8}'),
]
def mutate(name, old, new):
    if old is None:
        s = src
        if '1.24' in name:
            reps = [('(123**h)<<d', '(124**h)<<d'), ('lo+1<123000000', 'lo+1<124000000'),
                    ('scaled(f,123,100)', 'scaled(f,124,100)'), ('scaled(twist,123,100)', 'scaled(twist,124,100)'),
                    (">Q(123,100),'threshold'", ">Q(124,100),'threshold'")]
        else:
            reps = [('(123**h)<<d', '(122**h)<<d'), ('lo+1<123000000', 'lo+1<122000000'),
                    ('scaled(f,123,100)', 'scaled(f,122,100)'), ('scaled(twist,123,100)', 'scaled(twist,122,100)'),
                    (">Q(123,100),'threshold'", ">Q(122,100),'threshold'")]
        for o, n in reps:
            assert s.count(o) == 1, o
            s = s.replace(o, n)
        return s
    assert src.count(old) == 1, ('anchor', name)
    return src.replace(old, new)

EQUIVALENT = {
 'threshold 1.23->1.22 in constants() only':
   "weakens a fixed true rational inequality; 'threshold pin' still checks the 1.23 margin",
 'residue: loss bound relaxed':
   "the inline loss line is redundant; 'loss6 parity' still checks loss<=4 or (loss 6, a and b even)",
}
def execute(text):
    scope = {'__name__': 'variant'}
    exec(compile(text, 'altered-check.py', 'exec'), scope)
    out = StringIO()
    with redirect_stdout(out):
        scope['run']()
    return out.getvalue()
baseline = execute(src)
bad = 0
for name, old, new in cases:
    try:
        out = execute(mutate(name, old, new))
        if name in EQUIVALENT and out == baseline:
            verdict = 'EQUIVALENT, output identical (%s)' % EQUIVALENT[name]
        else:
            verdict = 'FAIL: escaped'; bad += 1
    except ValueError as e:
        tag = e.args[0]
        named = tag[0] if isinstance(tag, tuple) else tag
        if isinstance(named, str) and name not in EQUIVALENT:
            verdict = 'rejected by named tag %r' % (named,)
        else:
            verdict = 'FAIL: unexpected %r' % (tag,); bad += 1
    except Exception as e:
        verdict = 'FAIL: untagged %s %s' % (type(e).__name__, str(e)[:60]); bad += 1
    print('%-58s %s' % (name, verdict), flush=True)
print('mutations: %d, failures: %d' % (len(cases), bad))
print('PASS' if bad == 0 else 'FAIL')
sys.exit(1 if bad else 0)
