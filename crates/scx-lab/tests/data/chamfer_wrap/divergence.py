# Written for solidcorex. Apache-2.0.
"""PF6259. Independent check of the sweep formula: the removed tube of one wall's band over its whole
loop (no trim) as a closed triangulated surface, volume by the divergence theorem.
usage: divergence.py HOST zA half s N M"""
import math, sys
import numpy as np
import wrap_truth as wt
host, zA, half, s = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4])
N, M = int(sys.argv[5]), int(sys.argv[6])
F, G, centre = wt.host_fns(host, 35.0)
apex, nr, nl, e1 = wt.walls(zA, half, 0.0)
n = nr
w = np.arange(N) * (2 * math.pi / N)
c, dc, o = wt.rim(F, G, centre, apex, n, e1, w)
T = dc / np.linalg.norm(dc, axis=1)[:, None]
m = np.cross(n, T); m *= np.sign(((o - c) * m).sum(-1))[:, None]
def direction(p):
    d = np.cross(T, G(p)); d /= np.linalg.norm(d, axis=1)[:, None]
    return d * np.sign((d * n).sum(-1))[:, None]
def project(p):
    for _ in range(4):
        g = G(p); g = g - (g * T).sum(-1)[:, None] * T
        p = p - (F(p) / (g * g).sum(-1))[:, None] * g
    return p
h = s / M; arc = [c.copy()]; p = c.copy()
for _ in range(M):
    k1 = direction(p); k2 = direction(p + .5*h*k1); k3 = direction(p + .5*h*k2); k4 = direction(p + h*k3)
    p = project(p + h/6*(k1+2*k2+2*k3+k4)); arc.append(p.copy())
fw = c + s * m; fc = arc[-1]
# section boundary as a closed polyline: c -> fw (M steps) -> fc (M steps) -> arc back to c
ring = [c + (k / M) * (fw - c) for k in range(M)] + [fw + (k / M) * (fc - fw) for k in range(M)] + arc[::-1][:-1]
P = np.stack(ring, axis=1)  # (N, K, 3)
K = P.shape[1]; vol = 0.0
for i in range(N):
    j = (i + 1) % N
    for k in range(K):
        l = (k + 1) % K
        a, b, cc, d = P[i, k], P[j, k], P[j, l], P[i, l]
        vol += np.dot(a, np.cross(b, cc)) + np.dot(a, np.cross(cc, d))
print(abs(vol) / 6)
