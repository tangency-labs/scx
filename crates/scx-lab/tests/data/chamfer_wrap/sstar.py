# Written for solidcorex. Apache-2.0.
"""PF6259. s*: the least s at which a wall's host rail clears the trim all round (wrap starts).
usage: sstar.py HOST zA half [tilt] [Rm]   (Rm default 35, the case's torus)
EXPLORATORY at tilt != 0 (t2 zzQK): the rail-to-trim-plane threshold assumes the equal-q trim,
not established off the mirror plane."""
import math, sys
import numpy as np
import wrap_truth as wt

def rail_margin(host, zA, half, s, tilt, Rm, side, N=4000, M=200, w=None, depth=0):
    F, G, centre = wt.host_fns(host, Rm)
    apex, nr, nl, e1 = wt.walls(zA, half, tilt)
    n, other = (nr, nl) if side == "r" else (nl, nr)
    if w is None:
        w = (np.arange(N) + 0.5) * (2 * math.pi / N)
    c, dc, o = wt.rim(F, G, centre, apex, n, e1, w)
    T = dc / np.linalg.norm(dc, axis=1)[:, None]
    def direction(p):
        d = np.cross(T, G(p)); d /= np.linalg.norm(d, axis=1)[:, None]
        return d * np.sign((d * n).sum(-1))[:, None]
    def project(p):
        for _ in range(4):
            g = G(p); g = g - (g * T).sum(-1)[:, None] * T
            p = p - (F(p) / (g * g).sum(-1))[:, None] * g
        return p
    h = s / M; p = c.copy()
    for _ in range(M):
        k1 = direction(p); k2 = direction(p + .5*h*k1); k3 = direction(p + .5*h*k2); k4 = direction(p + h*k3)
        p = project(p + h/6*(k1+2*k2+2*k3+k4))
    f = ((p - apex) * (n - other)).sum(-1)
    i = int(np.argmin(f))
    if depth < 4:
        dw = (w[1] - w[0]) if len(w) > 1 else 0
        return rail_margin(host, zA, half, s, tilt, Rm, side, M=M, w=np.linspace(w[i] - dw, w[i] + dw, 401), depth=depth + 1)
    return f[i], p[i]

host = sys.argv[1]; zA, half = float(sys.argv[2]), float(sys.argv[3])
tilt = float(sys.argv[4]) if len(sys.argv) > 4 else 0.0
Rm = float(sys.argv[5]) if len(sys.argv) > 5 else 35.0
for side in (["r"] if tilt == 0 else ["r", "l"]):
    lo, hi = 0.01, 6.0
    for _ in range(50):
        mid = (lo + hi) / 2
        if rail_margin(host, zA, half, mid, tilt, Rm, side)[0] > 0: hi = mid
        else: lo = mid
    print(side, f"s* = {hi:.9f}", rail_margin(host, zA, half, hi, tilt, Rm, side)[1])
