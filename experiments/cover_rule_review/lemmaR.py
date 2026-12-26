import sys; sys.path.insert(0, str(__import__('pathlib').Path(__file__).resolve().parent))
from rcheck import *
# LR1: q drops under refinement when q_sigma > 1
D = x1**4 + x2**4 + x3**4
R = -(x1 - x2)**4 + x1**5 + x3**8
sig = ((1,0,0),(0,1,0),(0,0,1))
sub1 = ((1,1,0),(0,1,0),(0,0,1))   # c0 <= c1 side: x = a(e0+e1) + b e1 + e e2
sub2 = ((1,0,0),(1,1,0),(0,0,1))
for name, rays in [('sigma', sig), ('sigma1', sub1), ('sigma2', sub2)]:
    print('LR1', name, piece_status(D, R, rays))
# LR2: silent-looking refinement fails (N2') though sigma decides with q = 2
D = x1**2 + x2**2 + x3**2
R = -(x1 - x2)**2 + x3**4 - x3**2*(x1 + x2)**2
for name, rays in [('sigma', sig), ('sigma_prime', ((1,0,0),(0,1,0),(1,1,1)))]:
    print('LR2', name, piece_status(D, R, rays))
