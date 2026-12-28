"""NORDTEST spruce, Peuhkuri & Rode (2005), Table 1 and Fig. 3.
Hours, g/m2, RH percentage points. Table scores independent of graph fit.
"""
from itertools import product
from math import expm1, exp
from statistics import mean
from scipy.optimize import minimize_scalar

TRAIN = (1.19,1.23,1.19)
TEST = {'Byggforsk':(1.09,1.16,1.10), 'DTU':(1.20,1.17,1.18)}
READ = (22.,34.,43.)


def curve(hour,tau):
    """Last-day periodic change relative to start, divided by 8h gain."""
    if not 0<=hour<=24 or tau<=0:
        raise ValueError('invalid hour or time scale')
    if hour<=8:
        return expm1(-hour/tau)/expm1(-8/tau)
    return 1-expm1(-(hour-8)/tau)/expm1(-16/tau)


def fit(read=READ):
    peak = 42*mean(TRAIN)
    def loss(tau):
        return sum((peak*curve(t,tau)-v)**2 for t,v in zip((2,4,6),read))
    return minimize_scalar(loss,bounds=(.05,100),method='bounded').x


def swing(tau):
    """Equilibrium swing between the two RH endpoints, g/m2."""
    return 42*mean(TRAIN)*(-expm1(-24/tau))/(expm1(-8/tau)*expm1(-16/tau))


if __name__=='__main__':
    tau = fit()
    print('hours, swing, release branch',tau,swing(tau),
          [42*mean(TRAIN)*curve(t,tau) for t in (12,16,20)])
    trials = [fit([v+d for v,d in zip(READ,delta)]) for delta in product((-2,2),repeat=3)]
    print('readout sensitivity',min(trials),max(trials))
    errors = []
    for lab,values in TEST.items():
        err = [abs(mean(TRAIN)-v) for v in values]
        print(lab,mean(values),mean(err))
        errors.extend(err)
    print('MAE, max, relative max',mean(errors),max(errors),max(errors)/min(min(x) for x in TEST.values()))
    from buffer_step import run
    for seconds in (5,tau*3600):
        print(seconds,sum(run(t,h,capacity=.0005,tau=seconds)[0]!='-'
                          for t in range(-20,61) for h in (.1,.3,.5,.7,.9)))
