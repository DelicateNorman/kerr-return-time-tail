"""Illustration only. Compare delay.py for high-precision adaptive quadrature."""
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from numpy.polynomial.legendre import leggauss
x,u=np.meshgrid(np.geomspace(3e-5,.00999,460),np.linspace(-.040,.040,300))
mask=u+3*x+2*np.sqrt(1+x)-2>0
x,u=x[mask],u[mask]
w=.4
d=4-u-2*x
h0=d/(1+np.sqrt(1+x))
h=h0+w*(np.sqrt(d)-h0)
z=1-h*h/d
m=(h-h0)*(4+2*x*(h+h0)/d)
a2=1-x*x*z
beta=2-h
L=np.sqrt(6-u)
q=L*L-(2+x*beta)**2/a2
alpha=m/(6*x+u)
end=np.arcsinh(np.sqrt((.01/x-1)/alpha))
lam,rad=0,0
for v,weight in zip(*leggauss(100)):
    s=end*(v+1)/2
    Y=1+alpha*np.sinh(s)**2
    r=1+x*Y
    ker=end*weight/np.sqrt(6*x+u+2*x*(Y-1)*np.tanh(s)**2)
    lam+=ker
    rad+=ker*(2*r*(2*Y-beta)/(x*(Y*Y-z))+r*r+2*r)
D=2*rad+a2*q/L**2*(lam-np.cos(.6)*np.sin(2*L*lam)/(2*L))
field=np.full(mask.shape,np.nan)
field[mask]=np.log10(D)
fig,ax=plt.subplots(figsize=(9,4))
ax.set_facecolor('#f1f3f5')
p=ax.imshow(field,extent=[np.log10(3e-5),np.log10(.00999),-.04,.04],aspect='auto',origin='lower',cmap='viridis',vmin=3,vmax=8)
xx=np.geomspace(3e-5,.00999,500)
ax.plot(np.log10(xx),-3*xx-2*np.sqrt(1+xx)+2,color='#263c4c',lw=1.3)
ax.axhline(0,color='white',lw=.8,ls='--')
ax.text(-4.35,-.022,'No returning trajectory',color='#263c4c',size=12)
ax.text(-4.35,-.029,'at this periapsis and angular momentum',color='#263c4c',size=10)
ax.set_xlabel(r'Periapsis offset  $x=r_{\rm p}-1$')
ax.set_ylabel(r'Angular momentum offset  $u=6-L^2$')
ax.set_xticks([-4,-3,-2], [r'$10^{-4}$',r'$10^{-3}$',r'$10^{-2}$'])
fig.colorbar(p,ax=ax,label=r'$\log_{10}D$')
fig.tight_layout()
fig.savefig('throat.png',dpi=155)
