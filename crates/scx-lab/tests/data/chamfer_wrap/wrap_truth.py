#!/usr/bin/env python3
# Written for solidcorex. Apache-2.0.
"""PF6259. Option F (D95 / zzME) truth for the V-groove rim chamfer on a sphere, a rod or a torus.

The groove: z >= zA, |x'| <= (z - zA) tan(half), x' across the groove (the wedge turned by
`tilt` degrees about z for the torus). Each wall's plane meets the host in a closed loop (the
rim, extended on the regular closed support). The D59 section at a rim point lies in the
rim's normal plane: the wall foot s along the wall into the host, the host foot s (arc
length) along the host's section into the material, the chamfer the chord between them.
The removed region of one wall's construction is swept over the whole loop and kept only
where that wall's signed distance q is not less than the other's (zzME: equality of the two
q gives the shared trim). Volume by the normal-plane sweep: dV = |c'| (1 + u m'.T/|c'|) du dv dw
over the section polygon (the host arc as a fine polyline, Richardson in its count), clipped
by the trim half-plane; trapezoid in the loop angle (periodic) with Richardson in N.

usage: wrap_truth.py HOST zA half s [tilt] [Rm]   (the case's torus: Rm 35)
Checked: zzME's sphere table (5 degrees, zA 6.15: s 1.2 4137.605636, s 1.5 4109.790782) to the
digits given with base.py; divergence.py (the band as a closed triangulated surface) agrees
with the sweep to 1e-8 (one untrimmed band at zero tilt: it does not check the trim).
EXPLORATORY at tilt != 0 (t2 zzQK): the equal-q trim rests on the mirror symmetry of the
untilted groove; turned, the two walls' D59 chords meet the trim plane in different curves
(y' 5.983749433 against 6.050533715 at zA 8, half 45, s 0.3, tilt 15), so the clipped volumes
it gives there are not a truth.
"""
import math
import os
import sys

import numpy as np

R = 10.0  # sphere radius, rod radius, tube (minor) radius


def host_fns(host, Rm):
    if host == "sphere":
        def F(p):
            return (p * p).sum(-1) - R * R

        def G(p):
            return 2 * p
        return F, G, np.zeros(3)
    if host == "cylinder":  # axis along x through the origin
        def F(p):
            return p[..., 1] ** 2 + p[..., 2] ** 2 - R * R

        def G(p):
            g = 2 * p.copy()
            g[..., 0] = 0
            return g
        return F, G, np.zeros(3)
    if host == "torus":  # axis z through (0, -Rm, 0): the tube runs along x at the origin
        C = np.array([0.0, -Rm, 0.0])

        def F(p):
            d = p - C
            s2 = (d * d).sum(-1)
            return (s2 + Rm * Rm - R * R) ** 2 - 4 * Rm * Rm * (d[..., 0] ** 2 + d[..., 1] ** 2)

        def G(p):
            d = p - C
            s2 = (d * d).sum(-1)
            k = 4 * (s2 + Rm * Rm - R * R)
            g = k[..., None] * d
            g[..., 0] -= 8 * Rm * Rm * d[..., 0]
            g[..., 1] -= 8 * Rm * Rm * d[..., 1]
            return g
        return F, G, np.zeros(3)
    raise SystemExit("host: sphere | cylinder | torus")


def rot_z(v, deg):
    a = math.radians(deg)
    c, s = math.cos(a), math.sin(a)
    return np.array([c * v[0] - s * v[1], s * v[0] + c * v[1], v[2]])


def walls(zA, half, tilt):
    h, c = math.sin(math.radians(half)), math.cos(math.radians(half))
    apex = np.array([0.0, 0.0, zA])
    nr = rot_z(np.array([c, 0.0, -h]), tilt)
    nl = rot_z(np.array([-c, 0.0, -h]), tilt)
    e1 = rot_z(np.array([0.0, 1.0, 0.0]), tilt)
    return apex, nr, nl, e1


def rim(F, G, centre, apex, n, e1, w):
    """Points of the plane's loop round `centre` (projected) at angles w, and dc/dw."""
    o = centre - np.dot(centre - apex, n) * n
    e2 = np.cross(n, e1)
    d = np.cos(w)[:, None] * e1 + np.sin(w)[:, None] * e2
    dd = -np.sin(w)[:, None] * e1 + np.cos(w)[:, None] * e2
    rho = np.full(w.shape, R)
    for _ in range(80):
        p = o + rho[:, None] * d
        f = F(p)
        df = (G(p) * d).sum(-1)
        step = f / df
        rho -= step
        if np.max(np.abs(step)) < 1e-15:
            break
    p = o + rho[:, None] * d
    g = G(p)
    drho = -(g * (rho[:, None] * dd)).sum(-1) / (g * d).sum(-1)
    dc = drho[:, None] * d + rho[:, None] * dd
    return p, dc, o


def removed(host, zA, half, s, tilt=0.0, Rm=35.0, N=4096, M=64, side="r"):
    F, G, centre = host_fns(host, Rm)
    apex, nr, nl, e1 = walls(zA, half, tilt)
    n, other = (nr, nl) if side == "r" else (nl, nr)
    w = (np.arange(N) + 0.5) * (2 * math.pi / N)
    c, dc, o = rim(F, G, centre, apex, n, e1, w)
    hw = 1e-5
    _, dcp, _ = rim(F, G, centre, apex, n, e1, w + hw)
    _, dcm, _ = rim(F, G, centre, apex, n, e1, w - hw)
    speed = np.linalg.norm(dc, axis=1)
    T = dc / speed[:, None]

    def inward(Tv, cv):
        m = np.cross(n, Tv)
        sgn = np.sign(((o - cv) * m).sum(-1))
        return m * sgn[:, None]
    m = inward(T, c)
    mp = inward(dcp / np.linalg.norm(dcp, axis=1)[:, None], c)
    mm = inward(dcm / np.linalg.norm(dcm, axis=1)[:, None], c)
    dm_T = ((mp - mm) / (2 * hw) * T).sum(-1)
    # the host's section from c, arc length s, M RK4 steps, projected back each step
    def direction(p):
        d = np.cross(T, G(p))
        d /= np.linalg.norm(d, axis=1)[:, None]
        sg = np.sign((d * n).sum(-1))
        return d * sg[:, None]

    def project(p):
        for _ in range(4):
            g = G(p)
            g = g - (g * T).sum(-1)[:, None] * T  # stay in the normal plane
            p = p - (F(p) / (g * g).sum(-1))[:, None] * g
        return p
    hstep = s / M
    arc = [c.copy()]
    p = c.copy()
    for _ in range(M):
        k1 = direction(p)
        k2 = direction(p + 0.5 * hstep * k1)
        k3 = direction(p + 0.5 * hstep * k2)
        k4 = direction(p + hstep * k3)
        p = project(p + hstep / 6 * (k1 + 2 * k2 + 2 * k3 + k4))
        arc.append(p.copy())
    fw = c + s * m
    # polygon in (u, v): c, fw, then the arc from its end back to c
    pts = [c, fw] + arc[::-1][:-1]
    U = np.stack([((q - c) * m).sum(-1) for q in pts], axis=1)
    V = np.stack([((q - c) * n).sum(-1) for q in pts], axis=1)
    # trim: keep (n - other).(x - apex) >= 0, linear in (u, v): a + bu u + bv v
    dn = n - other
    a0 = ((c - apex) * dn).sum(-1)
    bu = (m * dn).sum(-1)
    bv = np.full(N, np.dot(n, dn))
    total = 0.0
    # NOCLIP=1: one wall's whole band, untrimmed (the single leaning plane's rim, no tips)
    noclip = os.environ.get("NOCLIP") == "1"
    for i in range(N):
        if noclip:
            poly = list(zip(U[i], V[i]))
        else:
            poly = clip(U[i], V[i], a0[i], bu[i], bv[i])
        if len(poly) < 3:
            continue
        A, Iu = moments(poly)
        total += speed[i] * A + dm_T[i] * Iu
    return abs(total) * (2 * math.pi / N)


def clip(U, V, a, bu, bv):
    out = []
    n = len(U)
    for k in range(n):
        u0, v0, u1, v1 = U[k], V[k], U[(k + 1) % n], V[(k + 1) % n]
        f0, f1 = a + bu * u0 + bv * v0, a + bu * u1 + bv * v1
        if f0 >= 0:
            out.append((u0, v0))
        if (f0 >= 0) != (f1 >= 0):
            t = f0 / (f0 - f1)
            out.append((u0 + t * (u1 - u0), v0 + t * (v1 - v0)))
    return out


def moments(poly):
    A = 0.0
    Iu = 0.0
    n = len(poly)
    for k in range(n):
        x0, y0 = poly[k]
        x1, y1 = poly[(k + 1) % n]
        cr = x0 * y1 - x1 * y0
        A += cr
        Iu += (x0 + x1) * cr
    return A / 2, Iu / 6


if __name__ == "__main__":
    host = sys.argv[1]
    zA, half, s = map(float, sys.argv[2:5])
    tilt = float(sys.argv[5]) if len(sys.argv) > 5 else 0.0
    Rm = float(sys.argv[6]) if len(sys.argv) > 6 else 35.0
    if tilt != 0.0:
        print("EXPLORATORY: tilt != 0, the equal-q trim is not established off the mirror plane (zzQK)", file=sys.stderr)
    prev = None
    for N, M in [(4096, 64), (8192, 128), (16384, 256)]:
        vr = removed(host, zA, half, s, tilt, Rm, N, M, "r")
        vl = vr if tilt == 0.0 else removed(host, zA, half, s, tilt, Rm, N, M, "l")
        tot = vr + vl
        rich = "" if prev is None else f" richardson {tot + (tot - prev) / 3:.9f}"
        print(f"N={N} M={M} right {vr:.9f} left {vl:.9f} sum {tot:.9f}{rich}", flush=True)
        prev = tot
