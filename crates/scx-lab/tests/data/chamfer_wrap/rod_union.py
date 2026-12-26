#!/usr/bin/env python3
# Written for solidcorex. Apache-2.0.
"""PF7999. The slit rod (radius 10 along x, 80 long) with both rims chamfered, at any tilt and
past s*, each wall at its own lean: F = C_a u C_b, C_w the rod cut by wall w alone with its whole
rim chamfered by the D59 section.

Over each point (y, z) of the rod's section the part keeps x <= c_a and x >= c_b, so it loses
max(0, c_b - c_a). c_a is the wall's own x inside the wall feet's loop and the bevel's outside it:
the chord between a station's two feet, s along the wall and s along the rod, both square to the
rim. Wall b is wall a turned half round z: c_b(y, z) = -c_a(-y, z) at b's lean. Polar midpoint sums,
the rays split at both feet's loops.

usage: rod_union.py zA half[,half_b] s tilt NTHETA NR
At 1024 1600 against wrap_truth.py (untilted) and union_truth.py (turned):
  6.15 5 1.2 0  25082.417399 (25082.417393)    6.15 5 1.41 0  25064.625580 (25064.625573)
  6.15 5 1.42 0 25063.664827 (25063.664820)    6.15 5 1.5 0   25055.554362 (25055.554355)
  6 5 1.5 0     25053.634737 (25053.634730)    8 45 0.3 0     25105.411038 (25105.411001)
  6 5 1.5 20    25053.643497 (25053.643489)
"""
import sys, numpy as np
R=10.; L=80.
zA,s,tilt=float(sys.argv[1]),float(sys.argv[3]),float(sys.argv[4]); ha,hb=(map(float,sys.argv[2].split(',')) if ',' in sys.argv[2] else [float(sys.argv[2])]*2); NT=int(sys.argv[5]); NR=int(sys.argv[6])
def wall(half):
    h,t=np.radians(half),np.radians(tilt)
    SG=1.
    n=np.array([-np.cos(h)*np.cos(t),-np.cos(h)*np.sin(t),-np.sin(h)])  # wall on the left: air at larger x; n into material (x -> -inf, below)
    def wallx(y,z): return -(n[1]*y+n[2]*(z-zA))/n[0]
    def feet(ph):
        ph=np.asarray(ph); y=R*np.sin(ph); z=R*np.cos(ph); P=np.stack([wallx(y,z),y,z],-1)
        N=np.stack([0*y,np.sin(ph),np.cos(ph)],-1)
        T=np.cross(np.broadcast_to(n,N.shape),N); T/=np.linalg.norm(T,axis=-1)[...,None]
        w=np.cross(T,n); w*=-np.sign((w*N).sum(-1))[...,None]
        Fw=P+s*w
        K=64; q=P.copy(); hs=s/K
        def dirn(q,sg):
            r=np.sqrt(q[...,1]**2+q[...,2]**2); m=np.stack([0*r,q[...,1]/r,q[...,2]/r],-1)
            d=np.cross(T,m); d/=np.linalg.norm(d,axis=-1)[...,None]
            return d*sg
        sg=np.sign((dirn(P,1.)*n).sum(-1))[...,None]
        for _ in range(K):
            k1=dirn(q,sg);k2=dirn(q+hs/2*k1,sg);k3=dirn(q+hs/2*k2,sg);k4=dirn(q+hs*k3,sg); q=q+hs/6*(k1+2*k2+2*k3+k4)
        return Fw,q
    M=8192; tab=np.arange(M)*2*np.pi/M; FW,FR=feet(tab)
    def per(v,ph):
        f=(ph/(2*np.pi)*M); i=np.floor(f).astype(int); w=f-i; o=0
        for k in range(-2,4):
            c=1.
            for j in range(-2,4):
                if j!=k: c=c*(w-j)/(k-j)
            o=o+c[...,None]*v[(i+k)%M]
        return o
    def chord(y,z,ph):
        u=np.full_like(y,.5)
        for _ in range(12):
            def S(p,u): a=per(FW,p); b=per(FR,p); return a+(b-a)*u[...,None],b-a
            p0,dv=S(ph,u); e=1e-5; p1,_=S(ph+e,u); p2,_=S(ph-e,u); dp=(p1-p2)/(2*e)
            ry=y-p0[...,1]; rz=z-p0[...,2]
            D=dp[...,1]*dv[...,2]-dp[...,2]*dv[...,1]
            dph=(ry*dv[...,2]-rz*dv[...,1])/D; du=(dp[...,1]*rz-dp[...,2]*ry)/D
            ph=ph+np.clip(dph,-.2,.2); u=u+np.clip(du,-.5,.5)
        p0,_=S(ph,u); return p0[...,0],u,np.hypot(y-p0[...,1],z-p0[...,2])
    tw=np.unwrap(np.arctan2(FW[:,1],FW[:,2])); rw=np.hypot(FW[:,1],FW[:,2])
    def rfoot(th):
        T=np.concatenate([tw-2*np.pi,tw,tw+2*np.pi]); return np.interp(th,T,np.tile(rw,3))
    def c(th,r):
        y=r*np.sin(th); z=r*np.cos(th); x=wallx(y,z); m=r>rfoot(th)
        if m.any():
            X,u,e=chord(y[m],z[m],th[m]); assert e.max()<1e-7,(e.max()); x=x.copy(); x[m]=np.minimum(x[m],X)
        return x
    return c,rfoot,FR
ca,fa,FRa=wall(ha); cb,fb,FRb=wall(hb)
tot=0.
th=(np.arange(NT)+.5)*np.pi*2/NT; th=np.where(th>np.pi,th-2*np.pi,th); g=(np.arange(NR)+.5)/NR
for b in np.array_split(th,max(1,NT//64)):
    r1=np.minimum(fa(b),fb(-b)); r2=np.maximum(fa(b),fb(-b))
    for lo,hi in ((0*b,r1),(r1,r2),(r2,0*b+R)):
        r=lo[:,None]+(hi-lo)[:,None]*g; TH=np.repeat(b[:,None],NR,1)
        gap=np.maximum(0,-cb(-TH,r)-ca(TH,r))
        tot+=(gap*r*((hi-lo)[:,None]/NR)).sum()*2*np.pi/NT
print(sys.argv[1:], "volume %.6f"%(np.pi*R*R*L-tot), "rail max x %.6f"%FRa[:,0].max())
