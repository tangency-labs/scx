# Written for solidcorex. Apache-2.0.
"""PF6259: the grooved hosts' volumes (no blend): sphere and torus by quadrature, the rod in
closed form. usage: base.py HOST zA half [tilt]"""
import math,sys
from numpy.polynomial.legendre import leggauss
R=10.0
def strip_disk(w,rho):
    if w>=rho: return math.pi*rho*rho
    return 2*(w*math.sqrt(rho*rho-w*w)+rho*rho*math.asin(w/rho))
def sphere_base(zA,half):
    t=math.tan(math.radians(half)); x,wt=leggauss(64); tot=0
    P=64;
    for k in range(P):
        a=zA+(R-zA)*k/P; b=zA+(R-zA)*(k+1)/P
        for xi,wi in zip(x,wt):
            z=(a+b)/2+(b-a)/2*xi; tot+=wi*(b-a)/2*strip_disk((z-zA)*t,math.sqrt(max(R*R-z*z,0)))
    return 4/3*math.pi*R**3-tot

def cyl_base(zA,half,L=80.0):
    t=math.tan(math.radians(half))
    g=4*t*((R*R-zA*zA)**1.5/3 - zA*(R*R*math.pi/4 - zA/2*math.sqrt(R*R-zA*zA) - R*R/2*math.asin(zA/R)))
    return math.pi*R*R*L-g
def torus_base(zA, half, tilt=0.0, Rm=35.0, P=200):
    """2 pi^2 Rm r^2 less the groove: for each height z and offset x' across the slit, the
    length along the apex (|a| <= 15, the boxes) where the torus is, in closed form from
    d^2 = (a + Rm cos tilt)^2 + (x' + Rm sin tilt)^2; Gauss-Legendre over x' and z."""
    t = math.tan(math.radians(half)); ct, st = math.cos(math.radians(tilt)), math.sin(math.radians(tilt))
    X, W = leggauss(24)
    def length(z, xp):
        rz = math.sqrt(max(R*R - z*z, 0.0)); k2 = (xp + Rm*st)**2
        def a_range(rad):  # a with d <= rad: |a + Rm ct| <= sqrt(rad^2 - k2)
            if rad*rad <= k2: return None
            h = math.sqrt(rad*rad - k2); return (-Rm*ct - h, -Rm*ct + h)
        out = a_range(Rm + rz); inn = a_range(Rm - rz)
        def clip(iv):
            if iv is None: return 0.0
            lo, hi = max(iv[0], -15.0), min(iv[1], 15.0); return max(hi - lo, 0.0)
        return clip(out) - clip(inn)
    tot = 0.0
    for k in range(P):
        a, b = zA + (R - zA)*k/P, zA + (R - zA)*(k+1)/P
        for xi, wi in zip(X, W):
            z = (a+b)/2 + (b-a)/2*xi; w = (z - zA)*t
            # inner: x' in [-w, w], split at the kinks is not needed for a smooth enough integrand
            inner = 0.0
            for Q in range(8):
                c0, c1 = -w + 2*w*Q/8, -w + 2*w*(Q+1)/8
                for xj, wj in zip(X, W):
                    inner += wj*(c1-c0)/2*length(z, (c0+c1)/2 + (c1-c0)/2*xj)
            tot += wi*(b-a)/2*inner
    return 2*math.pi**2*Rm*R*R - tot

if __name__ == "__main__":
    h = sys.argv[1]; zA, half = float(sys.argv[2]), float(sys.argv[3])
    if h == "torus":
        print(f"{torus_base(zA, half, float(sys.argv[4]) if len(sys.argv) > 4 else 0.0):.9f}")
    else:
        print(f"{ {'sphere': sphere_base, 'cylinder': cyl_base}[h](zA, half):.9f}")
