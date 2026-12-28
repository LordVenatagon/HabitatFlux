"""Warm equilibrium flow. Per dry mass, SI except Celsius, fixed pressure."""
import numpy as np
from habitat import EPSILON, CP_DA, CP_V, H_FG_0, h, ratio, density
from saturated import CL,P,D,ALPHA,NU


def saturation(t):
    p = 610.94*np.exp(17.625*t/(t+243.04))
    return EPSILON*p/(P-p)


def equilibrium(e,q):
    """Invert enthalpy and total water without continuing the dry branch into fog."""
    e,q = np.broadcast_arrays(np.asarray(e,float),np.asarray(q,float))
    if not np.isfinite(e+q).all() or np.any(q<0):
        raise ValueError('invalid inventory')
    def energy(t):
        v = np.minimum(q,saturation(t))
        return h(t,v)+CL*t*(q-v)
    if np.any(e<energy(0.)) or np.any(e>energy(60.)):
        raise ValueError('outside warm equilibrium interval')
    dry = (e-H_FG_0*q)/(CP_DA+CP_V*q)
    wet = (dry<0)|(q>saturation(np.maximum(0,dry)))
    t = np.maximum(0,dry)
    if wet.any():
        a,b = e[wet],q[wet]
        x = t[wet]
        for _ in range(15):
            v = saturation(x)
            slope = v*(1+v/EPSILON)*17.625*243.04/(x+243.04)**2
            latent = H_FG_0+(CP_V-CL)*x
            step = (h(x,v)+CL*x*(b-v)-a)/(CP_DA+CP_V*v+CL*(b-v)+latent*slope)
            x = np.clip(x-step,0,60)
            if abs(step).max()<1.e-11:
                break
        t = np.array(t)
        t[wet] = x
    v = np.minimum(q,saturation(t))
    l = q-v
    if abs(h(t,v)+CL*t*l-e).max()>1e-7:
        raise ArithmeticError('enthalpy inversion')
    rho = density(t,v,P)*(1+q)/(1+v)
    return t,v,l,rho


def diffusive(left,right,dl):
    """Flux times distance. Positive from left to right."""
    t,v,l = left[:3]
    r,w,m = right[:3]
    tf = .5*(t+r)
    cap = CP_DA+.5*(CP_V*(v+w)+CL*(l+m))
    jv,jl = D*(v-w),dl*(l-m)
    return ALPHA*cap*(t-r)+(H_FG_0+CP_V*tf)*jv+CL*tf*jl,jv+jl


def shift(f,i):
    return np.roll(f,-1,axis=i)


def back(f,i):
    return np.roll(f,1,axis=i)


class Warm:
    """Periodic horizontal direction, even scalar and odd normal velocity reflection."""
    def __init__(self,n,rh=.98,dl=1.e-6,g=9.81):
        if n<4 or dl<0 or not 0<=rh<=1:
            raise ValueError('invalid input')
        self.n,self.d,self.dl,self.g = n,.2/n,dl,g
        self.x = (np.arange(2*n)+.5)*np.pi/n
        self.q = np.full((2*n,2*n),ratio(25,rh,P))
        self.e = h(25,self.q)
        self.vel = np.zeros((2,*self.q.shape))
        self.ref = density(25,self.q[0,0],P)
        k = -4*np.sin(np.pi*np.fft.fftfreq(2*n))**2/self.d**2
        self.lap = k[:,None]+k[None,:]
        self.lap[0,0] = 1

    def div(self,u):
        return sum((a-back(a,i))/self.d for i,a in enumerate(u))

    def rhs(self,e,q,u):
        return self.transport(e,q,u,equilibrium(e,q))

    def transport(self,e,q,u,state):
        rho = state[-1]
        de,dq = np.zeros_like(e),np.zeros_like(q)
        du = np.zeros_like(u)
        for i,a in enumerate(u):
            r = [shift(f,i) for f in state[:3]]
            je,jq = diffusive(state,r,self.dl)
            for field,j,res in ((e,je,de),(q,jq,dq)):
                flux = a*np.where(a>=0,field,shift(field,i))+j/self.d
                res -= (flux-back(flux,i))/self.d
            for j,b in enumerate(u):
                speed = .5*(b+shift(b,i))
                other = shift(a,j)
                f = speed*np.where(speed>=0,a,other)+NU*(a-other)/self.d
                du[i] -= (f-back(f,j))/self.d
        # Odd reflected gravity, zero normal forcing on both symmetry planes.
        sign = np.ones(2*self.n)
        sign[self.n:] = -1
        buoy = self.g*sign[None,:]*(1-rho/self.ref)
        du[1] += .5*(buoy+shift(buoy,1))
        modes = np.fft.fft2(self.div(du))/self.lap
        modes[0,0] = 0
        phi = np.fft.ifft2(modes).real
        for i in range(2):
            du[i] -= (shift(phi,i)-phi)/self.d
        return de,dq,du

    def step(self,dt,power):
        y = self.e,self.q,self.vel
        def forward(y):
            cfl = dt*(np.sum(abs(y[2]).max(axis=(1,2)))/self.d+
                      4*max(NU,D,ALPHA,self.dl)/self.d**2)
            if dt<=0 or cfl>.75:
                raise ValueError('reduce timestep')
            de,dq,du = self.rhs(*y)
            return y[0]+dt*(de+power),y[1]+dt*dq,y[2]+dt*du
        stage = forward(forward(y))
        self.e,self.q,self.vel = (.5*(a+b) for a,b in zip(y,stage))


def cycle(job):
    n,dt,amplitude,g = job
    b = Warm(n,g=g)
    e0,q0 = b.e.mean(),b.q.mean()
    peak = speed = err = water = 0.
    for sign in (-1,1):
        power = sign*30*(1+amplitude*np.cos(b.x[:,None]))
        for j in range(round(60/dt)):
            b.step(dt,power)
            t,v,l,rho = equilibrium(b.e,b.q)
            peak = max(peak,l.mean())
            speed = max(speed,np.sqrt((b.vel**2).sum(axis=0).mean()))
            expected = e0-(1800 if sign==1 else 0)+sign*30*(j+1)*dt
            err = max(err,abs(b.e[:,:n].mean()-expected))
            water = max(water,abs(b.q[:,:n].mean()-q0))
        if sign<0:
            cold = t.mean()
    if err>1e-6 or water>1e-12 or abs(b.div(b.vel)).max()>1e-9:
        raise ArithmeticError('conservation')
    return [*job,cold,peak*1000,speed,l.mean()*1000,err,water]


if __name__=='__main__':
    import csv,sys
    from concurrent.futures import ProcessPoolExecutor
    out = csv.writer(sys.stdout,lineterminator='\n')
    out.writerow('n dt contrast g cold_C peak_liquid_g_kg peak_rms_m_s final_liquid_g_kg err_J_kg err_kg_kg'.split())
    with ProcessPoolExecutor(4) as pool:
        for row in pool.map(cycle,[(12,.1,0,9.81),(12,.1,.15,0),(12,.1,.15,9.81),
                                   (18,.1,.15,9.81),(18,.05,.15,9.81),(24,.05,.15,9.81)]):
            out.writerow(row)
            sys.stdout.flush()
