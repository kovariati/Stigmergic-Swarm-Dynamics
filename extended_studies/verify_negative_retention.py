"""Exact rational checks of the scalar threshold (Proposition 2) and outer orbit
(Proposition 3) with negative retention a0 = 1 - h*eps < 0.

Synchronized two-agent parameters: k = 49/25, A = 7/5, b = 1/10, M = 1.
(i)  h = 4/5, eps = 2 (a0 = -3/5): the inner orbit (10/71, 0) <-> (0, 10/71) and
     the outer orbit (1, 0) <-> (0, 1) are exact; the old trail resets strictly.
(ii) h = 1/2 < h_c = 50/91, eps = 3 (a0 = -1/2): every start on the 41 x 41 grid of
     the trail box reaches (0, 0) within ceil(M/eta) updates, eta = d0 - h(k d0 - b).
"""
from fractions import Fraction as Fr
import math, json, sys
k, A, b, M = Fr(49, 25), Fr(7, 5), Fr(1, 10), Fr(1)
d0 = min(M, A / k)
hc = d0 / (k * d0 - b)


def phi(d):
    return min(k * d, A)


def step(x, z, h, eps):
    a0 = 1 - h * eps; d = x - z
    e = -phi(d) if d >= 0 else phi(-d)
    clip = lambda v: min(M, max(Fr(0), v))
    return clip(a0 * x + h * (e - b)), clip(a0 * z + h * (-e - b)), a0 * x + h * (e - b), a0 * z + h * (-e - b)


res = {}
h, eps = Fr(4, 5), Fr(2)
ds = h * b / (h * k - 1); assert ds == Fr(10, 71)
x1, z1, rawx, rawz = step(ds, Fr(0), h, eps); assert (x1, z1) == (0, ds) and rawx < 0
x2, z2, _, _ = step(x1, z1, h, eps); assert (x2, z2) == (ds, 0)
o1 = step(Fr(1), Fr(0), h, eps); assert o1[:2] == (0, 1) and o1[2] < 0 and o1[3] > 1
res['inner_orbit'] = str(ds); res['inner_old_trail_raw'] = str(rawx); res['outer_old_trail_raw'] = str(o1[2]); res['outer_new_trail_raw'] = str(o1[3])
h, eps = Fr(1, 2), Fr(3); assert h < hc
eta = d0 - h * (k * d0 - b); nmax = math.ceil(M / eta); worst = 0
for i in range(41):
    for j in range(41):
        x, z = Fr(i, 40), Fr(j, 40)
        for t in range(1, nmax + 1):
            x, z, _, _ = step(x, z, h, eps)
            if x == 0 and z == 0:
                worst = max(worst, t); break
        assert x == 0 and z == 0
res.update(h_c=str(hc), eta=str(eta), bound_updates=nmax, grid_starts=41 * 41, max_updates_to_zero=worst)
print(json.dumps(res, indent=2))
if len(sys.argv) > 1:
    open(sys.argv[1], 'w').write(json.dumps(res, indent=2))
