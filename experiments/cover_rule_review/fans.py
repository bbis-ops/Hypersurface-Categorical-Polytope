import sys; sys.path.insert(0, str(__import__('pathlib').Path(__file__).resolve().parent)); sys.path.append(str(__import__('pathlib').Path(__file__).resolve().parents[1] / 'cover_rule_numeric'))
from n1check import *
import arrfan
SQ = [(1, 1), (-1, 1), (-1, -1), (1, -1)]
KITE = [(2, 0), (0, 1), (-1, 0), (0, -1)]
def run(name, D, poly, forms, start=0):
    fan = arrfan.fan(poly, forms, start)
    res = []
    for r in fan:
        ok, bad = n1(D, r)
        res.append(ok)
    print(f"{name}: {sum(res)}/{len(res)} pieces have (N1)", ['ok' if o else 'FAIL:'+str([tuple(map(str,u)) for u in r]) for o, r in zip(res, fan)] if not all(res) else '')
    return fan, res
DG1 = x1**2*x3**2 + x2**4 + x3**6
run('DG1 quadrant x1=0,x2=0', DG1, SQ, [(1,0,0),(0,1,0)])
run('DG1 x1=0, x1=x2', DG1, SQ, [(1,0,0),(1,-1,0)])
run('DG1 no x1=0 wall: x2=0, x1=x2', DG1, SQ, [(0,1,0),(1,-1,0)])
run('DG1 no x1=0 wall: x1=x2, x1=-x2', DG1, SQ, [(1,-1,0),(1,1,0)])
K2 = x1**4 + x2**2 + x3**6
run('K2 wall x2=0, axis ray', K2, KITE, [(0,1,0),(1,0,0)])
run('K2 wall split at x1=2x3/... (2,0,-1)', K2, KITE, [(0,1,0),(2,0,-1)])
P2 = x2**2 + x1**2*(x1 - x3/2)**2 + x3**6
run('P2 both rays', P2, SQ, [(0,1,0),(1,0,0),(2,0,-1)])
run('P2 axis only', P2, SQ, [(0,1,0),(1,0,0)])
run('P2 (1/2,0,1) only', P2, SQ, [(0,1,0),(2,0,-1)])
CE3 = (x2 - x1**2)**2 + x1**6 + x3**8
fan, res = run('CE3 quadrant', CE3, SQ, [(1,0,0),(0,1,0)])
for r, o in zip(fan, res): print('   ', [tuple(map(str,u)) for u in r], 'ok' if o else 'FAIL')
