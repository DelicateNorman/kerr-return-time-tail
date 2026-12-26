"""Independent initial-value integration and homogeneous normalization."""
from delay import chart,delay
from scipy.integrate import solve_ivp, quad
from scipy.special import zeta
import numpy as np
from mpmath import mp as mp
mp.dps=43
def integrate(x,u,w,phi):
    # Use original Carter equation, including the full polar dependence.
    z,beta,_,_=chart(x,u,w)
    a=mp.sqrt(1-x*x*z)
    ell=(2+beta*x)/a
    L=mp.sqrt(6-u)
    q=L*L-ell*ell
    def potential(X):
        r=1+X
        return (r*r+a*a-a*ell)**2-(X*X-x*x*z)*(r*r+q+(ell-a)**2)
    if abs(potential(x))>mp.mpf('1e-40'):
        raise ValueError('turning point')
    # Differentiate the unreduced potential at the turning point, then
    # use its exact quadratic Taylor polynomial for the acceleration.
    A,B,C=[float(mp.diff(potential,x,j))/(2*t) for j,t in ((1,1),(2,1),(3,2))]
    def stop(lam,y):
        return y[0]+float(x)-.01
    stop.terminal=True
    k2=float(x*x*z)
    a,ell,L,q,phi,x=map(float,(a,ell,L,q,phi,x))
    def leg(sign):
        def rhs(lam,y):
            dy,v,t=y
            X=x+dy
            r=1+X
            cos2=q/L**2*np.sin(sign*L*lam+phi)**2
            P=2*X+X**2-beta0-k2
            T=(r*r+a*a)*P/(X*X-k2)+a*ell-a*a*(1-cos2)
            return [v,A+B*dy+C*dy*dy,T]
        beta0=x*float(beta)
        result=solve_ivp(rhs,(0,1e5),[0.,0.,0.],events=stop,method='DOP853',
                         rtol=2e-12,atol=1e-18,max_step=.22)
        if result.status!=1:
            raise ArithmeticError("missing exit")
        return result.y[2,-1]
    return leg(-1)+leg(1)

cases=[('.001','1','.02','0'),('.00001','.03','.05','1.1'),
       ('.00081','0','.99','2'),('.009','-.035','.03','3.71'),
       ('.0001','-.00039','.8','.6'),('.0099999','.92','.997','.3')]
print('two-leg IVP tests incl. near-cut, u=0, negative u and small w')
for row in cases:
    args=tuple(map(mp.mpf,row))
    val=delay(*args)
    err=abs(integrate(*args)/float(val)-1)
    print(*row,mp.nstr(val,13),err<1e-9)
    if err>=1e-9:
        raise ArithmeticError("IVP discrepancy")

# Integrate the non-elementary model in w and transformed radius.
# Put Y=1+(m/u)sinh^2(s), so dY/Q0=2 ds.
def density(u,w):
    d=4-u
    gap=np.sqrt(d)*u/(2*(2+np.sqrt(d)))
    beta=u/2-w*gap
    z=(1-w)*gap*(2*np.sqrt(d)-(1-w)*gap)/d
    M=4*w*gap
    j=M*gap/(2*d*u*u*np.sqrt(6-u))
    def integrand(s):
        Y=1+M/u*np.sinh(s)**2
        return 8*(2*Y-beta)/(Y**2-z)
    # Truncation here is only for a floating-point diagnostic.
    F=quad(integrand,0,40,epsabs=2e-10,epsrel=2e-12)[0]
    return j*F**3/3

print('two-dimensional normalization quadrature')
for u in (1.,.167,.002,1e-7):
    val=quad(lambda w:density(u,w),0,1,epsabs=2e-10,epsrel=2e-11)[0]
    err=abs(val-32*zeta(3)/np.sqrt(6-u))
    print(u,round(val,9),err<1e-8)
    if err>=1e-8:
        raise ArithmeticError("normalization")
