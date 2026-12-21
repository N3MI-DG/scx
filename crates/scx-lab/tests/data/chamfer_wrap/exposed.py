#!/usr/bin/env python3
# Written for solidcorex. Apache-2.0.
"""PF6374. The V-groove's two rim chamfers trimmed where the two bevels really meet, at any tilt.

wrap_truth.py trims each wall's D59 cut on the walls' bisector plane, which is right only where
that plane mirrors the host (t2 zzQK: off it the two bevels cross the plane in different curves
and leave a step). Here each bevel is the same D59 chord surface, run on past the tips, and at
each slice square to the slit (y' fixed) the part is kept below the higher of the two (wall or
bevel) profiles, so they trim each other on their own intersection. For bevels that meet short
of the host's far side (s < s*); a bevel that runs round is not a height profile.
Slices by Gauss-Legendre in y', the area by a fine sum in x'.

usage: exposed.py HOST zA half s tilt NY NU NW      (cylinder | torus, Rm 35)
Checked against wrap_truth.py at zero tilt, a different integral (slices here, normal-plane sweep
there), at 400 60001 8000:
  torus 7.2 32.5 1.5: 69015.426488 (sweep 69015.426567)
  torus 8 45 0.3: 69059.895782 (69059.89578); cylinder 8 45 0.3: 25105.411001 (25105.41100)
Tilted 20 degrees, torus 7.2 32.5 1.5: 69011.654603 (200 20001 4000), 69011.654594 (400 60001
8000), 69011.654594 (800 60001 16000).
The chord interpolation's own count (65, 129, 257 lambda values) moves it to 69011.654594,
69011.654806 and 69011.654858 (t2 zzUH): a numerical reference, held to 0.01.
"""
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import wrap_truth as wt  # noqa: E402

host, zA, half, s, tilt = sys.argv[1], *map(float, sys.argv[2:6])
NY, NU, NW = map(int, sys.argv[6:9])
F,G,cen=wt.host_fns(host,35.0); apex,nr,nl,e1=wt.walls(zA,half,tilt); ex=wt.rot_z(np.array([1.,0,0]),tilt)
w=np.linspace(-math.pi,math.pi,NW,endpoint=False)
def surf(n,M=48):
    c,dc,o=wt.rim(F,G,cen,apex,n,e1,w); T=dc/np.linalg.norm(dc,axis=1)[:,None]
    m=np.cross(n,T); m*=np.sign(((o-c)*m).sum(-1))[:,None]
    def dr(p):
        d=np.cross(T,G(p)); d/=np.linalg.norm(d,axis=1)[:,None]; return d*np.sign((d*n).sum(-1))[:,None]
    h=s/M; p=c.copy()
    for _ in range(M):
        k1=dr(p);k2=dr(p+h/2*k1);k3=dr(p+h/2*k2);k4=dr(p+h*k3); p=p+h/6*(k1+2*k2+2*k3+k4)
    return c+s*m,p
lam=1-(1-np.linspace(0,1,65))**2
def curves(n):
    a,b=surf(n); out=[]
    for l in lam:
        P=a+l*(b-a); y=P@e1; u=P@ex; z=P[:,2]
        # the upper arc between the loop's extreme y'
        i,j=np.argmin(y),np.argmax(y); N=len(y)
        f=[(i+k)%N for k in range((j-i)%N+1)]; g=[(j+k)%N for k in range((i-j)%N+1)][::-1]
        t=f if z[f].mean()>z[g].mean() else g
        out.append((y[t],u[t],z[t]))
    return out
def cub(x,X,V):  # local cubic (4 points)
    k=min(max(np.searchsorted(X,x)-2,0),len(X)-4); X=X[k:k+4]; V=V[k:k+4]; r=0
    for i in range(4):
        q=1.
        for j in range(4):
            if i!=j: q*=(x-X[j])/(X[i]-X[j])
        r+=q*V[i]
    return r
CR,CL=curves(nr),curves(nl); tn=math.tan(math.radians(half))
def hz(U,Y):
    p=U[:,None]*ex+Y*e1;
    if host=='torus': rho=np.hypot(p[:,0],p[:,1]+35.)-35.; q=100-rho**2
    else: q=100-p[:,1]**2
    return np.sqrt(np.maximum(q,0))
def f(C,U,Y,sg):
    pts=[(cub(Y,y,u),cub(Y,y,z)) for y,u,z in C if y[0]<Y<y[-1]]
    full=C[0][0][0]<Y<C[0][0][-1]
    if len(pts)<2: return np.full_like(U,1e9)
    P=np.array(pts); a=sg*P[:,0]; o=np.argsort(a); r=np.interp(sg*U,a[o],P[o,1],right=1e9)
    wall=zA+sg*U/tn if full else np.full_like(U,-1e9); return np.where(sg*U<a[0],wall,r)
gx,gw=np.polynomial.legendre.leggauss(NY); lo=max(max(y[0] for y,_,_ in C[-7:]) for C in (CR,CL)); hi=min(min(y[-1] for y,_,_ in C[-7:]) for C in (CR,CL))
U=np.linspace(-9,9,NU); tot=0.; last=[]
for x,q in zip(gx,gw):
    Y=(lo+hi)/2+(hi-lo)/2*x; a,b=f(CR,U,Y,1),f(CL,U,Y,-1)
    A=np.maximum(hz(U,Y)-np.where(np.maximum(a,b)<-1e8,1e9,np.maximum(a,b)),0).sum()*(U[1]-U[0]); tot+=q*A*(hi-lo)/2; last.append((Y,A))
V={'torus':2*math.pi**2*35*100,'cylinder':8000*math.pi}[host]
print(host,zA,half,s,tilt,'N',NY,NU,NW,'y range %.3f %.3f'%(lo,hi),'end areas %.2e %.2e'%(last[0][1],last[-1][1]),'body %.6f'%(V-tot))
