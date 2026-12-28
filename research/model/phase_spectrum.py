"""Differentiate the conserved-variable flux away from the phase boundary."""
import numpy as np
from phase_flow import equilibrium,diffusive,saturation,h
from stratification import T,W,BETA,GAMMA,matrix
from saturated import S,CL,operator
from finite_modes import NU,ALPHA,D,CASES


def conserved(t,q):
    v = min(saturation(t),q)
    return np.array([h(t,v)+CL*t*(q-v),q])


def centered(fun,x,steps):
    return np.column_stack([(fun(x+e)-fun(x-e))/(2*d)
                            for e,d in zip(np.diag(steps),steps)])


def flux_operator(case,height,q,dl,step=1.):
    state = conserved(T,q)
    ref = equilibrium(*state)
    def j(y):
        return np.array(diffusive(equilibrium(*y),ref,dl))
    def b(y):
        return 9.81*(1-equilibrium(*y)[3]/ref[3])
    grad = np.array(CASES[case])/(9.81*np.array([BETA,GAMMA]))
    J = centered(lambda x:conserved(*x),np.array([T,q]),np.array([1e-4,1e-8])*step)
    eps = np.array([.1,1e-8])*step
    k2 = 2*(np.pi/height)**2
    a = np.zeros((3,3))
    a[0,0] = -NU*k2
    a[0,1:] = .5*centered(b,state,eps)[0]
    a[1:,0] = -J@grad
    a[1:,1:] = -k2*centered(j,state,eps)
    return a


def compare():
    for case,H in [('steady',.15),('wave',.30)]:
        for q in [W,S+.001]:
            a = (operator(case,H,.001,1e-6) if q>S else
                 matrix(*CASES[case],NU,ALPHA,D,2*(np.pi/H)**2,.5))
            for step in [1.,.5]:
                b = flux_operator(case,H,q,1e-6,step)
                left,right = np.linalg.eigvals(a),np.linalg.eigvals(b)
                mismatch = max(min(abs(right-z)) for z in left)
                yield case,q,step,max(left.real),max(right.real),mismatch


if __name__=='__main__':
    for row in compare():
        print(*row)
