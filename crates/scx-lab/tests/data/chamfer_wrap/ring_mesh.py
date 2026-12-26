#!/usr/bin/env python3
# Written for solidcorex. Apache-2.0.
"""PF7095. One wall's ring by D59's words alone: at each rim point p, in the plane square to the rim, a foot on
the wall and a foot on the torus, each s from p measured along the face ('arc', the law) or straight
('chord', for comparison); the flat between them. Volume: the closed surface's (flat, wall strip, torus
strip) signed tetrahedra. Shares nothing with wrap_truth.py or union_truth.py.

usage: ring_mesh.py zA half s tilt arc|chord
"""
import sys, numpy as np
zA,half,s,tilt=map(float,sys.argv[1:5]); LAW=sys.argv[5]; R,r=35.,10.; C=np.array([0,-35.,0])
def F(p):
    q=p-C; rho=np.hypot(q[...,0],q[...,1]); return (rho-R)**2+q[...,2]**2-r*r
def G(p):
    q=p-C; rho=np.hypot(q[...,0],q[...,1]); k=2*(rho-R)/rho
    return np.stack([k*q[...,0],k*q[...,1],2*q[...,2]],-1)
unit=lambda v:v/np.linalg.norm(v,axis=-1,keepdims=True)
def ring(side,nt,nu):
    a,t=np.radians(half),np.radians(tilt); rot=np.array([[np.cos(t),-np.sin(t),0],[np.sin(t),np.cos(t),0],[0,0,1]])
    n=rot@np.array([side*np.cos(a),0,np.sin(a)])      # into the groove's air
    d=rot@np.array([0,1.,0]); w=np.cross(n,d)
    o=np.array([0,0,zA]); c=o-w*((o@w)) ; c=o+w*(-(o[2])/w[2])   # the wall's point at height 0 under the root
    th=np.arange(nt)*2*np.pi/nt; e=np.cos(th)[:,None]*d+np.sin(th)[:,None]*w
    lo,hi=np.zeros(nt),np.full(nt,19.)                  # out of the tube along each ray in the wall
    g=np.linspace(0,19,400); vals=np.array([F(c+x*e) for x in g]); k=(vals>0).argmax(0); lo=g[k-1]; hi=g[k]
    for _ in range(60):
        m=(lo+hi)/2; out=F(c+m[:,None]*e)>0; hi=np.where(out,m,hi); lo=np.where(out,lo,m)
    p=c+((lo+hi)/2)[:,None]*e
    gn=unit(G(p)); T=unit(np.cross(gn,n));
    into=unit(np.cross(n,T)); into*=np.where((into*gn).sum(-1,keepdims=True)<0,1,-1)       # in the wall, into the part
    f1=p+s*into
    b=unit(np.cross(T,gn)); b*=np.where((b@n)[:,None]<0,1,-1)                               # along the torus, off the wall's air
    # q(phi)= p + rad*(cos phi b + sin phi gn), F=0, rad from 0 to s: the torus's own arc in the section
    def onarc(rad):
        phi=np.zeros(nt)
        for _ in range(8):
            v=np.cos(phi)[:,None]*b+np.sin(phi)[:,None]*gn; q=p+rad*v
            dv=-np.sin(phi)[:,None]*b+np.cos(phi)[:,None]*gn
            phi=phi-F(q)/(np.ravel(rad*np.ones((nt,1)))*(G(q)*dv).sum(-1))
        return p+rad*(np.cos(phi)[:,None]*b+np.sin(phi)[:,None]*gn)
    top=np.full(nt,s); m=64
    if LAW=='arc':                                       # the straight reach whose arc is s long
        for _ in range(4):
            P=np.stack([p]+[onarc(top[:,None]*k/m) for k in range(1,m+1)],1)
            L=lambda Q:np.linalg.norm(np.diff(Q,axis=1),axis=-1).sum(1)
            top=top*s/((4*L(P)-L(P[:,::2]))/3)
    u=np.linspace(0,1,nu+1); arc=np.stack([p]+[onarc(top[:,None]*x) for x in u[1:]],1)
    f2=arc[:,-1]; flat=f2[:,None]+(f1-f2)[:,None]*u[None,:,None]; wall=f1[:,None]+(p-f1)[:,None]*u[None,:,None]
    V=0
    for S in (arc,flat,wall):
        S=S-c; A=S[:,:-1];B=S[:,1:];A2=np.roll(A,-1,0);B2=np.roll(B,-1,0); det=lambda x,y,z:(x*np.cross(y,z)).sum()
        V+=(det(A,B,B2)+det(A,B2,A2)+det(A,B,A2)+det(B,B2,A2))/12
    return abs(V), p
for side in(-1,1):
    v=[ring(side,n,m)[0] for n,m in((400,20),(800,40),(1600,80))]
    print(LAW,s,tilt,side,' '.join(f'{x:.7f}' for x in v),'extrapolated %.7f'%(v[2]+(v[2]-v[1])/3))
