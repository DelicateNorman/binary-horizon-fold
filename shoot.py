"""Floating point condition check for the full mean-curvature equation.
Two shots, one from each pole. Flux and log radius are both divided by q.
"""
import math
from scipy.integrate import solve_ivp
from scipy.optimize import root
from functools import lru_cache
import numpy as np
from math import exp,sin,cos,sinh,cosh,sqrt,hypot,log,pi

def arc(L,d,U0,north,H,tol):
    q=exp(-L)
    C=exp(-q*d/2)
    # Both shots start at a small positive angular distance from the pole.
    start=(q*H if north else 1)*1.e-6
    direction=1 if north else -1
    def rhs(l,Y):
        U,Z=Y
        a=exp(l)
        t=2*(sin(a/2) if north else cos(a/2))
        s=sin(a)
        v=q*(U-d)
        R=hypot(t,2*sinh(v/2))
        w=cosh(q*U/2)+C*q/(2*R)
        P=q*Z/s
        B=w**4
        inv=1/sqrt(B*B-P*P)
        F=2*((s*a)*(sinh(q*U/2)/q)-C*(s/R)*(a/R)*(sinh(v)/R))
        return direction*a/s*Z*inv, direction*w**3*F*(B*inv)
    S=solve_ivp(rhs,(log(start),log(pi/2)),[U0,0.0],method="DOP853",
                rtol=tol,atol=tol,max_step=1.5)
    if not S.success: raise ArithmeticError(S.message)
    return S.y[:,-1]

def solve(L,x,tol=3e-10):
    H=x*sqrt(L)
    @lru_cache(maxsize=64)
    def residual(y,b):
        d=2*L+sqrt(L)*y
        return arc(L,d,d+H,True,H,tol)-arc(L,d,b,False,H,tol)
    sol=root(lambda Y:residual(*Y),[-x-1/(2*x),.4],tol=1e-9)
    err=max(abs(residual(*sol.x)))
    if not err<2e-7:raise ArithmeticError((L,x,err))
    return *sol.x,err

if __name__=="__main__":
    print("L   x        y           b         equator error      change under tighter tolerance")
    for L in [16,64,256,512]:
        for x in [.45,1/sqrt(2),1.,1.5]:
            y,b,e=solve(L,x)
            y2,b2,e2=solve(L,x,3e-12)
            shift=max(abs(y-y2),abs(b-b2))
            if shift>1.e-6:raise ArithmeticError(shift)
            print("%3d %.6f %11.7f %10.7f    %.2e           %.2e"%(L,x,y,b,e,shift))
