"""Volume of two united cylinders whose rim is chamfered, each foot d along its wall's section
in the plane square to the rim, at every station (D59, D70 = B). No kernel.
A: radius 1 about x, length 6. B: radius rb, axis leaning `lean` to x, from the origin, 1/sin + 2 long.
Added volume = int ds of the section's area less its moment about the rim's curvature (normal planes)."""
import sys
from math import *
def dot(a,b): return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]
def add(a,b,k=1.0): return (a[0]+k*b[0],a[1]+k*b[1],a[2]+k*b[2])
def mul(a,k): return (a[0]*k,a[1]*k,a[2]*k)
def cross(a,b): return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def unit(a): return mul(a,1/sqrt(dot(a,a)))
def leg(n):
    xs,ws=[],[]
    for i in range(n):
        x=cos(pi*(i+0.75)/(n+0.5))
        for _ in range(100):
            p0,p1=1.0,x
            for k in range(2,n+1): p0,p1=p1,((2*k-1)*x*p1-(k-1)*p0)/k
            dp=n*(x*p1-p0)/(x*x-1); dx=p1/dp; x-=dx
            if abs(dx)<1e-16: break
        xs.append(x); ws.append(2/((1-x*x)*dp*dp))
    return sorted(zip(xs,ws))
def run(rb,lean,d,n,m,steps):
    c,s=cos(radians(lean)),sin(radians(lean))
    ax=(c,0.0,s); e1=(-s,0.0,c); e2=(0.0,1.0,0.0); X=(1.0,0.0,0.0)
    G=leg(m); total=0.0; h=2*pi/n
    for k in range(n):
        th=k*h; u,v=rb*cos(th),rb*sin(th); du,dv=-v,u; q=sqrt(1-v*v)
        qd=-v*dv/q; qdd=-(dv*dv-v*v)/q-(v*dv)**2/q**3
        mk=lambda t,a,b: add(add(mul(ax,t),e1,a),e2,b)
        E=mk((q-u*c)/s,u,v); E1=mk((qd-du*c)/s,du,dv); E2=mk((qdd+u*c)/s,-u,-v)
        sp=sqrt(dot(E1,E1)); T=mul(E1,1/sp); K=mul(add(E2,T,-dot(E2,T)),1/sp**2)
        def curve(axis,out):
            def dirn(P):
                r=add(P,axis,-dot(P,axis)); return unit(cross(T,r))
            sg=1.0 if dot(dirn(E),out)>0 else -1.0
            f=lambda P: mul(dirn(P),sg)
            got=[]; P=E; at=0.0
            for x,_ in G+[(1.0,0)]:
                x=0.5*d*(x+1); z=(x-at)/steps
                for _ in range(steps):
                    a=f(P); b=f(add(P,a,z/2)); g=f(add(P,b,z/2)); w=f(add(P,g,z))
                    P=add(P,add(add(a,w),add(b,g),2.0),z/6)
                at=x; got.append((P,f(P)))
            return got
        nA=(0.0,E[1],E[2]); nB=mul(add(E,ax,-dot(E,ax)),1/rb)
        B=curve(ax,nA); A=curve(X,nB)
        N=unit(add(nA,T,-dot(nA,T))); M=cross(T,N); kn,km=dot(K,N),dot(K,M)
        def path(pts):
            a=mx=my=0.0
            for P,D,w in pts:
                r=add(P,E,-1.0); x,y,dx,dy=dot(r,N),dot(r,M),dot(D,N),dot(D,M)
                a+=w*0.5*(x*dy-y*dx); mx+=w*0.5*x*x*dy; my-=w*0.5*y*y*dx
            return a,mx,my
        wq=[0.5*d*w for _,w in G]
        fb,fa=B[-1][0],A[-1][0]; ch=add(fa,fb,-1.0)
        p1=path([(P,D,w) for (P,D),w in zip(B,wq)])
        p2=path([(add(fb,ch,0.5*(x+1)),ch,0.5*w) for x,w in G])
        p3=path([(P,D,w) for (P,D),w in zip(A,wq)])
        a,mx,my=[p1[i]+p2[i]-p3[i] for i in range(3)]
        total+=h*sp*copysign(1.0,a)*(a-kn*mx-km*my)
    hole=0.0
    for y,w in leg(60):
        z=pi/2*y; vv=rb*sin(z); hole+=w*pi/2*rb*cos(z)*2*sqrt(rb*rb-vv*vv)*sqrt(1-vv*vv)
    V0=6*pi+(1/s+2)*pi*rb*rb-hole/s
    return V0,total,V0+total
rb,lean,d=map(float,sys.argv[1:4])
for n,m,st in [(64,6,2),(128,8,4),(256,8,8)]:
    print(n,m,st,*("%.10f"%x for x in run(rb,lean,d,n,m,st)))
