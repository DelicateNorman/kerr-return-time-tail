"""Independent exact identities and 30-place coefficient checks."""
from pathlib import Path
import json, re, copy
from flint import arb, ctx
import sympy as sm
ctx.prec=180

def need(condition):
    if not condition:
        raise ValueError("mismatch")

def constants():
    A=32*arb(3).zeta()*(6*(1/arb(6).sqrt()).asin()-arb(5).sqrt())
    K=256*arb(3).zeta()/arb(6).sqrt()
    return A,K

def check(data):
    need(set(data)=={"A","K","R","time","measure","log"})
    for key,ans in zip(("A","K"),constants()):
        y=data[key]
        need(type(y) is str and re.fullmatch(r"[1-9][0-9]{0,3}\.[0-9]{30}",y))
        need(abs(arb(y)-ans)<arb("5e-31"))
    for key,n in zip(("R","time","measure","log"),(7,4,2,2)):
        a=data[key]
        need(type(a) is list and len(a)==n)
        need(all(type(v) is int and abs(v)<100 for v in a))
    X,b,u,B,C=sm.symbols('X b u B C')
    # B=k^2, C=cos^2(theta).
    r=1+X
    Delta=X**2-B
    P=r**2+(1-B)-(b+2)
    calQ=6-u-2*(b+2)+(1-B)
    R=P**2-Delta*(r*r+calQ)
    t=(r*r+1-B)*P/Delta+b+2-(1-B)*(1-C)
    def dot(key,terms):
        return sum(c*v for c,v in zip(data[key],terms))
    need(sm.expand(R-dot("R",[X**3,u*X**2,b*X,B*X,b*b,B,u*B]))==0)
    need(sm.cancel(t-dot("time",[r*(2*X-b)/Delta,r*r,r,(1-B)*C]))==0)
    # Differentiate the inverse map with h as a free coordinate.
    x,h=sm.symbols('x h')
    d=4-u-2*x
    b0=x*(2-h)
    B0=x*x*(1-h*h/d)
    m=sm.diff(R,X).subs({X:x,B:B0,b:b0})/x
    J=sm.det(sm.Matrix([b0,B0/2]).jacobian([x,h]))
    num,den=data['measure']
    need(num>0 and den>0 and sm.gcd(num,den)==1)
    need(sm.cancel(J+sm.Rational(num,den)*x*x*m/d)==0)
    # Far-overlap coefficient at u -> 0 and its radial-volume multiplier.
    eps,Y,n,beta,z=sm.symbols('eps Y n beta z',positive=True)
    integrand=4*(2*Y-beta)/(Y**2-z)/sm.sqrt(
        (Y-1)*(n+(1+6*eps)*(Y-1)+2*eps*(Y-1)**2))
    term=sm.limit(Y*integrand.diff(eps).subs(eps,0),Y,sm.oo)
    need([term,3*term]==data['log'])

if __name__=="__main__":
    data=json.loads(Path('data.json').read_text())
    check(data)
    print("validated Kerr identities and rounded A,K",data["A"],data["K"])
    mutants=[]
    for k,v in data.items():
        for i in range(1 if isinstance(v,str) else len(v)):
            d=copy.deepcopy(data)
            if isinstance(v,str):
                d[k]=v[:-1]+str((int(v[-1])+1)%10)
            else:
                d[k][i]+=1
            mutants.append(d)
    mutants+=[dict(data,bogus=0),dict(data,K='nan'),dict(data,A=11),dict(data,R=[1])]
    for d in mutants:
        try:
            check(d)
        except ValueError:
            continue
        raise ArithmeticError("accepted altered data")
    print("mutations rejected",len(mutants))
