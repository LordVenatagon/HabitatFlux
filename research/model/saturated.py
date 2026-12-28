"""Warm, saturated tangent model with suspended liquid. No fallout or ice."""
import numpy as np
from finite_modes import NU,ALPHA,D,CASES,BETA,GAMMA,P,T,ratio,h,density
from habitat import EPSILON,CP_DA,CP_V,H_FG_0

CL = 4180.
S = ratio(T,1,P)
DS = S*(1+S/EPSILON)*17.625*243.04/(T+243.04)**2
L = H_FG_0+(CP_V-CL)*T


def state(t,total):
    vapor = ratio(t,1,P)
    if total<=vapor:
        raise ValueError('saturated tangent requires positive liquid content')
    rho = density(t,vapor,P)*(1+total)/(1+vapor)
    return np.array([np.log(rho),h(t,vapor)+CL*t*(total-vapor)])


def jacobian(liquid):
    if liquid<=0:
        raise ValueError('two-phase interior only')
    return np.array([[-BETA-DS/(EPSILON+S),1/(1+S+liquid)],
                     [CP_DA+CP_V*S+CL*liquid+L*DS,CL*T]])


def transport(liquid,dl):
    if dl<0:
        raise ValueError('negative diffusivity')
    capacity = jacobian(liquid)[1,0]
    sensible = CP_DA+CP_V*S+CL*liquid
    return np.array([[(ALPHA*sensible+D*L*DS)/capacity,0.],
                     [(D-dl)*DS,dl]])


def operator(case,H,liquid,dl):
    # Same imposed potential-temperature and total-water slopes as dry examples.
    nt,nw = CASES[case]
    grad = np.array([nt/(9.81*BETA),nw/(9.81*GAMMA)])
    k2 = 2*(np.pi/H)**2
    m = np.zeros((3,3))
    m[0,0] = -NU*k2
    m[0,1:] = -.5*9.81*jacobian(liquid)[0]
    m[1:,0] = -grad
    m[1:,1:] = -k2*transport(liquid,dl)
    return m


if __name__=='__main__':
    for case,H in [('steady',.15),('wave',.30)]:
        for dl in (0.,1e-6,D):
            print(case,H,dl,np.linalg.eigvals(operator(case,H,.001,dl)))
