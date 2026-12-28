"""Decide random 4-variable cube-cone germs with polar4d and record verdicts (resumable jsonl)."""
import json, os, sys, time, signal
from fractions import Fraction
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', '..'))
sys.path.insert(0, HERE)
from families4d import random_case, to_pari_str, CUBE
from gitcalculator import polar4d as P4


class TO(Exception):
    pass


def handler(*a):
    raise TO()


def one(sd):
    c = random_case(sd)
    D, R = to_pari_str(c['D']), to_pari_str(c['R'])
    rec = {'seed': sd, 'D': D, 'R': R, 'pieces': [c['D_pieces'], c['R_pieces']]}
    t = time.time()
    try:
        r = P4.Germ4(D, R, CUBE, seed=1).decide()
        rec['verdict'] = r.law
        if r.law == 'power':
            rec['q'] = str(r.q)
            rec['B'] = r.B_exact.decimal(15)
            rec['B_minpoly'] = str(r.B_minpoly)
            rec['carrier'] = [a.note for a in r.arcs if getattr(a, 'B_exact_value', None) is not None
                              and a.B_exact_value == r.B_exact][:3]
    except P4.Undecided as e:
        rec['verdict'] = 'UNDECIDED'; rec['why'] = str(e)[:300]
    except ValueError as e:
        rec['verdict'] = 'OUTSIDE_OR_ERROR'; rec['why'] = str(e)[:300]
    except Exception as e:
        rec['verdict'] = 'CRASH'; rec['why'] = '%s: %s' % (type(e).__name__, str(e)[:300])
    rec['secs'] = round(time.time() - t, 2)
    return rec


def run(seeds, out, limit=300):
    import subprocess
    done = set()
    if os.path.exists(out):
        for l in open(out):
            done.add(json.loads(l)['seed'])
    for sd in seeds:
        if sd in done:
            continue
        t = time.time()
        try:
            res = subprocess.run([sys.executable, __file__, 'one', str(sd)], capture_output=True, text=True,
                                 timeout=limit)
            rec = json.loads(res.stdout.strip().splitlines()[-1])
        except subprocess.TimeoutExpired:
            c = random_case(sd)
            rec = {'seed': sd, 'D': to_pari_str(c['D']), 'R': to_pari_str(c['R']), 'verdict': 'TIMEOUT',
                   'secs': limit}
        except Exception as e:
            rec = {'seed': sd, 'verdict': 'CRASH', 'why': 'runner: %s' % e, 'secs': round(time.time() - t, 2)}
        with open(out, 'a') as f:
            f.write(json.dumps(rec) + '\n')
        print(sd, rec['verdict'], rec.get('q'), rec.get('B'), rec['secs'], rec.get('why', '')[:120], flush=True)


if __name__ == '__main__':
    if sys.argv[1] == 'one':
        print(json.dumps(one(int(sys.argv[2]))))
        sys.exit(0)
    a, b = int(sys.argv[1]), int(sys.argv[2])
    run(range(a, b), sys.argv[3], int(sys.argv[4]) if len(sys.argv) > 4 else 300)
