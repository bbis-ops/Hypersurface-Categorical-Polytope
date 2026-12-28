"""Compare polar4d's exact laws with the theory-free maximizer direct4d.deep_direct4.

For a decided law Delta(s) ~ C s^(1/(1-q)) (q < 1), the ratio direct / predicted at small s must stay <= 1 up to
the next-order correction and approach 1; for zero response (q >= 1 or rho = 0) the direct value must be ~0."""
import json, math, os, sys
from fractions import Fraction
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from families4d import random_case
from direct4d import deep_direct4


def predicted(q, B, s):
    q = float(Fraction(q))
    C = (1 - q) * q ** (q / (1 - q)) * B ** (1 / (1 - q))
    return C * s ** (1 / (1 - q))


def main(inp, out, svals=(1e-2, 1e-3, 1e-4)):
    done = set()
    if os.path.exists(out):
        done = {json.loads(l)['seed'] for l in open(out)}
    for l in open(inp):
        rec = json.loads(l)
        if rec['seed'] in done or rec['verdict'] not in ('power', 'zero'):
            continue
        c = random_case(rec['seed'])
        row = {'seed': rec['seed'], 'verdict': rec['verdict'], 'q': rec.get('q'), 'B': rec.get('B'), 'points': []}
        zero = rec['verdict'] == 'zero' or Fraction(rec['q']) >= 1
        for s in svals:
            val, p = deep_direct4(c['D'], c['R'], Fraction(s).limit_denominator(10 ** 12), samples=20000,
                                  starts=30, seed=rec['seed'])
            pt = {'s': s, 'direct': float(val), 'x4': math.exp(p[0])}
            if not zero:
                pr = predicted(rec['q'], float(rec['B']), s)
                pt['predicted'] = pr
                pt['ratio'] = float(val) / pr
            row['points'].append(pt)
        with open(out, 'a') as f:
            f.write(json.dumps(row) + '\n')
        print(row['seed'], row['verdict'], row['q'], row['B'],
              [('%.3g' % p['ratio']) if 'ratio' in p else ('%.2g' % p['direct']) for p in row['points']], flush=True)


if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2])
