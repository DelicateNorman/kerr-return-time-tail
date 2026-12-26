"""Complete two-leg delay via hyperbolic radial quadrature."""
from mpmath import mp as m

def chart(x,u,w):
    d=4-u-2*x
    sigma=1+m.sqrt(1+x)
    h0=d/sigma
    gap=m.sqrt(d)-h0
    if not (0<w<1 and gap>0):
        raise ValueError('outside regular chart')
    h=h0+w*gap
    z=1-h*h/d
    M=w*gap*(4+2*x*(h+h0)/d)
    return z,2-h,M,gap

def delay(x,u,w,phi):
    c=m.mpf('.01')
    if not (0<x<c and -1<=u<=1):
        raise ValueError('invalid cut')
    z,beta,M,_=chart(x,u,w)
    a2=1-z*x*x
    L=m.sqrt(6-u)
    q=L**2-(2+x*beta)**2/a2
    # Y-1=alpha sinh^2(s) removes the square root at the lower endpoint.
    alpha=M/(6*x+u)
    end=m.asinh(m.sqrt((c/x-1)/alpha))
    def kernel(s):
        v=alpha*m.sinh(s)**2
        return 2/m.sqrt(6*x+u+2*x*v*m.tanh(s)**2)
    def radial(s):
        Y=1+alpha*m.sinh(s)**2
        r=1+x*Y
        return kernel(s)*(2*r*(2*Y-beta)/(x*(Y**2-z))+r*r+2*r)
    nodes=m.linspace(0,end,int(1+end/4)+1)
    Lam=m.quad(kernel,nodes)
    polar=a2*q/L**2*(Lam-m.cos(2*phi)*m.sin(2*L*Lam)/(2*L))
    return 2*m.quad(radial,nodes)+polar

def leading(u,w):
    z,beta,M,_=chart(m.mpf(0),u,w)
    return 4*m.sqrt(u/z)*m.asinh(2*m.sqrt((4-u)*u*z)/M)

def samples():
    m.dps=55
    # Isolate the single radial logarithm by a difference in log scale.
    # This is a fixed-u diagnostic. It does not extract the unknown H.
    for u0 in ('.0001','.05','.75'):
        u=m.mpf(u0)
        lim=-8+u*(14+(2-u)/(6-u))
        for w0 in ('.001','.42','.999'):
            w=m.mpf(w0)
            f=leading(u,w)
            vals=[]
            for k in (5,10,18,28):
                ep=m.mpf(10)**(-k)
                x=u*ep
                vals.append((x*m.sqrt(u)*delay(x,u,w,m.mpf('.3'))-f)/ep)
            slopes=[(b-a)/(m.log(10)*j) for a,b,j in zip(vals,vals[1:],(5,8,10))]
            print(u0,w0,*[m.nstr(v,10) for v in slopes],m.nstr(lim,10))
            if abs(slopes[-1]-lim)>.03:
                raise ArithmeticError('logarithm test inconclusive')
if __name__=="__main__":
    print("u w finite log slopes (5:10,10:18,18:28), fixed-u comparison")
    samples()
