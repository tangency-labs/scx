# Written for solidcorex. Apache-2.0.
"""Row PF8640: what a chamfer d takes off both rims of `torus_groove_rim`'s groove at cylinder radius rc.

A height field over the torus, no kernel. Near the upper rim the body is x <= 10, rho <= rc and z >= the
torus's height. Each chamfer holds d along both faces from the edge at every station, square to the edge
(D59): on the plane a length, on the torus the arc of the section by the plane square to the edge, found by
RK4; on the cylinder d up the ruling and d of arc round the tube. Its band is the lines between the feet, run
on past the corner, and it takes off all that lies below it: the two bands meet in the mitre where one
passes the other. V = 16 int_0^45deg int (max(face, cylinder) - torus) rho, the angle split at the corner
and at the mitre's two ends, the radius at the foot and the mitre.

    python3 groove_mitre_truth.py 10.5,1.4 11,1     (numpy, scipy)
    10.5 1.4 104.239486   11 1 59.303420 (PF5934's own derivation: 59.30340 +- 2e-4)
"""
import sys

import numpy as np
from numpy.polynomial import chebyshev as C
from scipy.optimize import brentq

R, r, X = 12.0, 5.0, 10.0


def zt(q):
    return np.sqrt(np.maximum(r * r - (q - R) ** 2, 0))


def feet(t, d, n=200):
    """the feet of the rim x = 10 at y = t: on the plane, on the torus"""
    q = np.hypot(X, t)
    z = zt(q)
    e = np.stack([0 * t, 0 * t + 1, -(q - R) * t / q / z], -1)
    e /= np.linalg.norm(e, axis=1)[:, None]

    def rate(s):
        u, v = s
        q = R + r * np.cos(v)
        eu = np.stack([-np.sin(u), np.cos(u), 0 * u], -1)
        ev = np.stack([-np.sin(v) * np.cos(u), -np.sin(v) * np.sin(u), np.cos(v)], -1)
        a, b = (eu * e).sum(1), (ev * e).sum(1)
        m = np.hypot(a, b) * np.where(a > 0, 1, -1)
        return np.stack([-b / m / q, a / m / r])

    s, h = np.stack([np.arctan2(t, X), np.arctan2(z, q - R)]), d / n
    for _ in range(n):
        k1 = rate(s)
        k2 = rate(s + h / 2 * k1)
        k3 = rate(s + h / 2 * k2)
        s = s + h / 6 * (k1 + 2 * k2 + 2 * k3 + rate(s + h * k3))
    q = R + r * np.cos(s[1])
    on = np.stack([q * np.cos(s[0]), q * np.sin(s[0]), r * np.sin(s[1])], -1)
    return np.stack([0 * t + X, t - d * e[:, 2], z + d * e[:, 1]], -1), on


def removed(rc, d, panels=2, reach=6.0, degree=60):
    k = np.cos(np.pi * (np.arange(degree + 1) + 0.5) / (degree + 1))
    fits = [C.chebfit(k, f, degree) for f in feet(reach * k, d)]
    rates = [C.chebder(f) / reach for f in fits]

    def face(x, y):
        """the plane's band over (x, y)"""
        t = np.array(y, float)
        for _ in range(30):
            a, b = (C.chebval(t / reach, f).T for f in fits)
            da, db = (C.chebval(t / reach, f).T for f in rates)
            span = a[:, 0] - b[:, 0]
            w = (X - x) / span
            p = a + (b - a) * w[:, None]
            dw = -(X - x) * (da[:, 0] - db[:, 0]) / span**2
            slope = da + (db - da) * w[:, None] + (b - a) * dw[:, None]
            dt = np.clip((y - p[:, 1]) / slope[:, 1], -0.5, 0.5)
            t = np.clip(t + dt, -reach, reach)
            if np.abs(dt).max() < 1e-13:
                break
        return p[:, 2]

    v = np.arctan2(zt(rc), rc - R) + d / r
    za, qb, zb = zt(rc) + d, R + r * np.cos(v), r * np.sin(v)

    def cylinder(q):
        return za + (q - rc) * (za - zb) / (rc - qb)

    def passes(u, q):
        return face(np.array([q * np.cos(u)]), np.array([q * np.sin(u)]))[0] - cylinder(q)

    gauss = np.polynomial.legendre.leggauss(12)

    def nodes(lo, hi, n):
        e = np.linspace(lo, hi, n + 1)
        h = (hi - lo) / n / 2
        return ((e[:-1] + h) + h * gauss[0][:, None]).T.ravel(), np.tile(gauss[1], n) * h

    corner = np.arccos(X / rc)
    wall = brentq(passes, corner + 1e-12, corner + 0.02, args=(rc,))
    inner = brentq(passes, corner, corner + 0.06, args=(qb,))
    total = 0.0
    for lo, hi in ((0, corner), (corner, wall), (wall, inner), (inner, np.pi / 4)):
        for u, wu in zip(*nodes(lo, hi, panels)):
            top = min(X / np.cos(u), rc)

            def band(q, u=u):
                return face(q * np.cos(u), q * np.sin(u))

            def part(a, b, f):
                q, w = nodes(a, b, 2)
                return np.sum((f(q) - zt(q)) * q * w)

            if u >= inner:
                total += wu * part(qb, top, cylinder)
                continue
            ends = (R + r * np.cos(v + 0.30), R + r * np.cos(v - 0.06))
            foot = brentq(lambda q: band(np.array([q]))[0] - zt(q), *ends)
            if u < wall:
                total += wu * part(foot, top, band)
            else:
                meet = brentq(lambda q, u=u: passes(u, q), qb, rc)
                total += wu * (part(foot, meet, band) + part(meet, top, cylinder))
    return 16 * total


if __name__ == "__main__":
    for ask in sys.argv[1:]:
        rc, d = map(float, ask.split(","))
        print(f"{rc:g} {d:g}", *(f"{removed(rc, d, n):.6f}" for n in (1, 2, 3)))
