"""Exact identities and a separate high-precision integral of the cap correction."""
import sympy as S
import mpmath as mp
r,A,x,z,q,eta,V,u,p,P,sn,cs,w,ws,wt,dp,G,g,dG=S.symbols(
    "r A x z q eta V u p P sn cs w ws wt dp G g dG",positive=True)
def zero(t):
    if S.simplify(t)!=0:raise ArithmeticError(t)

# Check the radial and angular components of the static lapse identity.
f=(A*r-1)/(A*r+1)
R=r*(A+1/r)**2
Db=lambda t:S.diff(t,r)/(A+1/r)**2
zero(Db(R)-f)
zero(Db(f)-2*A/R**2)
zero(Db(Db(f))+2*f*Db(Db(R))/R)
zero(Db(f)*Db(R)*R-f*(1-Db(R)**2-R*Db(Db(R))))
zero(Db(Db(f))+2*Db(f)*Db(R)/R)
print("Static lapse derivatives and Ricci components checked.")

# Euler equation, inclination equation and Green identity (sn,cs stand for sin,cos).
energy=w**4*sn*S.sqrt(1+p**2)
flux=S.diff(energy,p)
J=S.diff(energy,w)*ws
D=S.diff(flux,p)*dp+S.diff(flux,w)*(ws*p+wt)+S.diff(flux,sn)*cs
zero((D-J)*S.sqrt(1+p**2)/(sn*w**4)-
     (dp/(1+p**2)+(cs/sn+4*wt/w)*p-4*ws/w))
# (sn*G')'=sn*G, p=u', P'=J
zero(g*P+G*J-sn*G*u-sn*g*p-(G*(J-sn*u)+g*(P-sn*p)))
print("Euler, inclination and Green identities checked.")

# Differentiate the inner kernel before any integration by parts.
rho=S.sqrt(1+x*x)
K=x*(1+eta*V)/(x*x+(1+eta*V)**2)**S.Rational(3,2)*(1+eta/(2*rho))**3
first=S.diff(K,eta).subs(eta,0)
zero(first-3*x/(2*rho**4)-x*(x*x-2)*V/rho**5)
V0=-2*S.log((1+rho)/2)
zero(S.diff(x*S.diff(V0,x),x)+2*x/rho**3)
zero(S.diff(x**2/rho**3,x)+x*(x*x-2)/rho**5)
# Pull back the two polynomials in z=1/rho, with reversed orientation.
zero(-S.diff(1/rho,x)*S.Rational(3,2)/rho-3*x/(2*rho**4))
zero(-S.diff(1/rho,x)*(-2+2/rho)-S.diff(V0,x)*x**2/rho**3)
print("Inner profile, mass derivative and polynomial reduction checked.")

mp.mp.dps=75
def direct(x):
    r=mp.sqrt(1+x*x)
    return 3*x/(2*r**4)-2*mp.log((1+r)/2)*x*(x*x-2)/r**5
num=mp.quad(direct,[0,1,mp.sqrt(2),3,10,mp.inf])
if abs(num+mp.mpf(1)/4)>mp.mpf("1e-65"):raise ArithmeticError(num)
print("Independent unintegrated coefficient quadrature agrees with -1/4 to < 1e-65.")
