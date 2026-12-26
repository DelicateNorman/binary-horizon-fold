"""Independent curvature ODE using the meridian inclination, integrated by RK45."""
from math import exp,log,sqrt,sinh,cosh,hypot,pi,sin,cos,tan
from scipy.integrate import solve_ivp
from shoot import solve

def endpoint(L,x,y,b,north):
    q=exp(-L)
    D=2*L+sqrt(L)*y
    H=sqrt(L)*x
    sign=1 if north else -1
    def rhs(l,Y):
        U,A=Y
        a=exp(l)
        alpha=q*A/a
        u=q*U
        v=q*(U-D)
        t=2*(sin(a/2) if north else cos(a/2))
        R=hypot(t,2*sinh(v/2))
        C=exp(-q*D/2)
        w=cosh(u/2)+C*q/(2*R)
        f=tan(alpha)/alpha if alpha else 1.
        # alpha' = 4 w_u/w - (cot a + 4 w_a/w) tan alpha
        J=2*(a*a*(sinh(u/2)/q)-C*(a/R)**2*
             (sinh(v)/R-sign*sin(a)/R*tan(alpha)))
        return A*f,A*(1-a/tan(a)*f)+J/w
    S=solve_ivp(rhs,(log((q*H if north else 1)*2.e-7),log(pi/2)),
                [D+H if north else b,0.],rtol=3e-11,atol=3e-12,
                method="RK45",max_step=.55)
    if not S.success:raise ArithmeticError(S.message)
    return S.y[:,-1]

def check(L,x,y,b):
    u,p=endpoint(L,x,y,b,True)
    v,r=endpoint(L,x,y,b,False)
    return max(abs(u-v),abs(p+r))

if __name__=="__main__":
    err=0.
    bad=0
    for L in (16,64,256,512):
        for x in (.45,1/sqrt(2),1.,1.5):
            y,b,_=solve(L,x,3e-12)
            err=max(err,check(L,x,y,b))
            for dy,db in [(.01,0),(0,-.01)]:
                if check(L,x,y+dy,b+db)>1.e-3:bad+=1
    if not (err<1e-6 and bad==32):raise ArithmeticError((err,bad))
    print("Inclination ODE agrees in 16 trials to < 1e-6 and rejects",bad,"mismatches.")
