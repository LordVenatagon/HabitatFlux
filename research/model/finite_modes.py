"""Finite layer, periodic horizontal direction, free-slip fixed scalar boundaries."""
import numpy as np
from stratification import matrix, BETA, GAMMA, T, W, P
from habitat import partition, ratio, h, density

NU, ALPHA, D = 1.5e-5, 2e-5, 2.5e-5
CASES = {'wave':(.010,-.009),'steady':(-.009,.010)}


def onset(nt,nw,d=D):
    if nt+nw<=0 or d<=0:
        raise ValueError('requires positive total stratification and diffusivity')
    a,b,c = NU,ALPHA,d
    rates = {'steady':-(nt*c+nw*b)/(a*b*c),
             'wave':-((a+b)*nt+(a+c)*nw)/((a+b)*(a+c)*(b+c))}
    mode = max(rates,key=rates.get)
    if rates[mode]<=0:
        return 'none',np.inf
    return mode,(8*np.pi**4/rates[mode])**.25


class Layer:
    def __init__(self,case,H,n):
        self.nt,self.nw = CASES[case]
        self.k = k = np.pi/H
        self.n = n
        self.H = H
        freq = np.fft.fftfreq(n)*n
        self.dx,self.dz = 1j*k*freq[:,None],1j*k*freq[None,:]
        self.keep = (abs(freq[:,None])<n/3)&(abs(freq[None,:])<n/3)
        self.k2 = -(self.dx**2+self.dz**2).real
        self.inv = 1/np.where(self.k2==0,1,self.k2)
        self.loss = np.array([NU,ALPHA,D])[:,None,None]*self.k2
        self.phase = 2*np.pi*np.arange(n)/n
        self.x,self.z = self.phase[:,None],self.phase[None,:]
        self.linear = matrix(self.nt,self.nw,NU,ALPHA,D,2*k*k,.5)
        vals,vecs = np.linalg.eig(self.linear)
        j = vals.real.argmax()
        self.lam = vals[j]
        self.mode = vecs[:,j]/vecs[0,j]
        self.left = np.linalg.inv(vecs)[j]*vecs[0,j]

    def initial(self,amp):
        a,b,c = self.mode.real*amp
        return np.fft.fft2(np.array([-2*self.k*a*np.sin(self.x),
                                     b*np.cos(self.x),c*np.cos(self.x)])*np.sin(self.z))

    def velocity(self,y):
        return self.dz*self.inv*y[0],-self.dx*self.inv*y[0]

    def rhs(self,y):
        u,w = self.velocity(y)
        ur,wr = np.fft.ifft2([u,w]).real
        adv = ur*np.fft.ifft2(self.dx*y).real+wr*np.fft.ifft2(self.dz*y).real
        r = -np.fft.fft2(adv)-self.loss*y
        r[0] += self.dx*(y[1]+y[2])
        r[1] -= self.nt*w
        r[2] -= self.nw*w
        return r*self.keep

    def advance(self,y,dt):
        a = self.rhs(y)
        b = self.rhs(y+dt*a/2)
        c = self.rhs(y+dt*b/2)
        d = self.rhs(y+dt*c)
        return (y+dt*(a+2*b+2*c+d)/6)*self.keep

    def norm(self,y):
        w = self.velocity(y)[1]
        fundamental = -4*np.array([w[1,1],y[1,1,1],y[2,1,1]]).imag/self.n**2
        return abs(self.left@fundamental),np.linalg.norm(w)/self.n**2

    def moisture(self,y):
        part = slice(0,self.n//2+1)
        z = self.z[:,part]/self.k-self.H/2
        bt,bw = np.fft.ifft2(y[1:]).real[:,:,part]
        t = T+(bt+self.nt*z)/(9.81*BETA)
        w = W+(bw+self.nw*z)/(9.81*GAMMA)
        ps = 610.94*np.exp(17.625*t/(t+243.04))
        from habitat import EPSILON
        return np.max(P*w/(EPSILON+w)/ps),w.min()


def experiment(job):
    case,H,n,dt,amp,duration = job
    b = Layer(case,H,n)
    y = b.initial(amp)
    initial = b.norm(y)[0]
    peak = rh = courant = 0.
    for j in range(round(duration/dt)):
        y = b.advance(y,dt)
        u,w = np.fft.ifft2(b.velocity(y)).real
        courant = max(courant,dt*(abs(u)+abs(w)).max()*n/(2*H))
        r,minimum = b.moisture(y)
        rh = max(rh,r)
        peak = max(peak,b.norm(y)[1])
        if not np.isfinite(y).all() or courant>1 or rh>=1 or minimum<0:
            raise ValueError((job,j,courant,rh))
    final,rms = b.norm(y)
    return [*job,b.lam.real,np.log(final/initial)/duration,final/initial,rms,peak,rh,courant]


def parcel(t,w):
    """Equilibrium of a fixed enthalpy parcel with all condensate retained."""
    tf,wf,liquid,ice = partition(h(t,w),w,P)
    if ice:
        raise ValueError('warm comparison only')
    bulk = density(tf,wf,P)*(1+w)/(1+wf)
    return tf,wf,liquid,bulk


if __name__=='__main__':
    import csv,sys
    from concurrent.futures import ProcessPoolExecutor
    jobs = [(case,H,18,.5,1e-9,300) for case,H in
            [('steady',.11),('steady',.15),('wave',.25),('wave',.30)]]
    jobs += [(case,H,n,dt,amp,seconds)
             for case,H,amp,seconds in [('steady',.15,.0001,3600),('wave',.30,.0005,1800)]
             for n,dt in [(18,.5),(24,.5),(24,.25)]]
    out = csv.writer(sys.stdout,lineterminator='\n')
    out.writerow('case H n dt amp duration eigenrate log_gain_rate gain final_rms peak_rms peak_RH CFL'.split())
    with ProcessPoolExecutor(4) as p:
        for row in p.map(experiment,jobs):
            out.writerow(row)
            sys.stdout.flush()
