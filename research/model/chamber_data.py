"""Separate external benchmarks. No production defaults."""
from statistics import mean

# Elkilani, Table 6.1. Nominal and measured tracer decay rates per hour.
HIGH = (2.687,(2.056,1.904,1.720))
LOW = (1.343,(.925,.941))


def score(train,test):
    k = mean(train[1])/train[0]
    pred = k*test[0]
    return (k,pred,mean(abs(pred-x) for x in test[1]),
            mean(abs(test[0]-x) for x in test[1]))


def srm1453(density,kelvin):
    """NIST SP 260-175 abstract. W/(m K)."""
    if not (37<=density<=46 and 281<=kelvin<=313):
        raise ValueError('outside reference range')
    return .00111-.0000424*density+.000115*kelvin


def oxygen(t):
    """Illustrative ml O2/h at 28.6 g. Restrict to selected study comparisons."""
    if t not in (20,25,26):
        raise ValueError('unsupported comparison')
    return (5.65-.127*t)*28.6


if __name__=='__main__':
    for train,test in [(HIGH,LOW),(LOW,HIGH)]:
        print(score(train,test))
    for t in (281,299.15,313):
        print(t,srm1453(40,t))
    for t in (20,25,26):
        print(t,oxygen(t),oxygen(t)/22.414/3600*1000)
