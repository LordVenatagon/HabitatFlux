"""Local unsaturated thermal and vapor stratification. Constant reference pressure.
Example coefficients are mathematical inputs, not estimates from a measured flow.
"""
import numpy as np
from habitat import EPSILON,ratio,density

P = 101325.
T = 25.
W = ratio(T,.5,P)
BETA = 1/(T+273.15)
GAMMA = (1-EPSILON)/((EPSILON+W)*(1+W))


def neutral(dw):
    """Exact equal-pressure temperature change needed for unchanged density."""
    return (T+273.15)*(density(T,W+dw,P)/density(T,W,P)-1)


def matrix(nt,nw,nu,alpha,diff,k2,chi):
    """State = vertical velocity, thermal buoyancy, vapor buoyancy.
    nt and nw are signed contributions to squared buoyancy frequency (s^-2).
    """
    if min(nu,alpha,diff,k2)<=0 or not 0<=chi<=1:
        raise ValueError('positive rates and a valid projection required')
    return np.array([[-nu*k2,chi,chi],[-nt,-alpha*k2,0],[-nw,0,-diff*k2]])


def coeff(nt,nw,nu,alpha,diff,k2,chi):
    a,b,c = nu*k2,alpha*k2,diff*k2
    return np.array([1.,a+b+c,a*b+a*c+b*c+chi*(nt+nw),
                     a*b*c+chi*(nt*c+nw*b)])


def stable(*args):
    _,p,q,r = coeff(*args)
    return p>0 and q>0 and r>0 and p*q>r


def critical(nt,nw,nu,alpha,k2,chi):
    """Positive vapor diffusivities at stationary or Hopf neutral modes."""
    a,b = nu*k2,alpha*k2
    roots = []
    # r(c) = (ab + chi*nt)c + chi*nw*b
    if a*b+chi*nt:
        c = -chi*nw*b/(a*b+chi*nt)
        if c>0 and coeff(nt,nw,nu,alpha,c/k2,k2,chi)[2]>0:
            roots.append(('stationary',c/k2))
    # p*q-r = (a+b)c² + [(a+b)²+chi*nw]c + (a+b)q(0)-r(0)
    for c in np.roots([a+b,(a+b)**2+chi*nw,
                       (a+b)*(a*b+chi*(nt+nw))-chi*nw*b]):
        if np.isreal(c) and c.real>0:
            d = float(c.real)/k2
            if coeff(nt,nw,nu,alpha,d,k2,chi)[2]>0:
                roots.append(('oscillatory',d))
    return roots


if __name__=='__main__':
    print('beta gamma neutral_1g/kg',BETA,GAMMA,neutral(.001))
    for nt,nw in [(.010,-.009),(-.009,.010)]:
        for diff in (2e-5,2.5e-5):
            args = nt,nw,1.5e-5,2e-5,diff,100.,.5
            print(nt,nw,diff,np.linalg.eigvals(matrix(*args)),stable(*args))


        print("neutral modes",critical(nt,nw,1.5e-5,2e-5,100.,.5))
