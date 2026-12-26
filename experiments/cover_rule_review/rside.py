import sys; sys.path.insert(0, str(__import__('pathlib').Path(__file__).resolve().parent)); sys.path.append(str(__import__('pathlib').Path(__file__).resolve().parents[1] / 'cover_rule_numeric'))
from rcheck import *
import arrfan
SQ = [(1, 1), (-1, 1), (-1, -1), (1, -1)]
r = [(1,1,1),(-1,1,1),(-1,-1,1),(1,-1,1)]
diag02 = [(r[0], r[1], r[2]), (r[0], r[2], r[3])]
def cover(name, D, R, pieces):
    rows = [piece_status(D, R, p) for p in pieces]
    qs = [q for _, _, q, _ in rows if q is not None]
    qhat = min(qs) if qs else None
    chat = 1 if qhat is None else min(qhat, 1)
    n1all = all(n for _, n, _, _ in rows)
    G = n1all and all(z is None or z >= chat for *_, z in rows)
    print(f'{name}: per piece {[st for st, *_ in rows]}; q_hat = {qhat}; (G) with cut {chat}: {G}; least zero ratios {[str(z) for *_, z in rows]}')
M1 = (x1**4 + x2**4 + x3**4, x1*x3 - (x2 - x3/2)**2*x3)
cover('M1 diag02', *M1, diag02)
cover('M1 split x1=0', *M1, arrfan.fan(SQ, [(1,0,0)]))
cover('M1 quadrants', *M1, arrfan.fan(SQ, [(1,0,0),(0,1,0)]))
RH1 = (x1**4 + x2**4 + x3**4, -(x1 - x3/2)**2 - x2**2 + x3**3)
cover('RH1 diag02', *RH1, diag02)
cover('RH1 cut 2x1=x3, x2=0', *RH1, arrfan.fan(SQ, [(2,0,-1),(0,1,0)]))
