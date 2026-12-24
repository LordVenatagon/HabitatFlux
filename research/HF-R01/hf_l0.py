"""HabitatFlux HF-T01/T02 R01, Python 3 standard library only.
Engineering test scenarios, NOT animal husbandry parameters. No experimental calibration.
Sources: ASHRAE Fundamentals 2025 Ch1 (moist air equations), Ferrotec
Thermoelectric Reference Guide §11 (module polynomial model). Saturation pressure
uses Magnus approximation over the test range. All other scenario inputs assumed.
Run: python hf_l0.py ; outputs CSV alongside script.
"""
import math, csv
from pathlib import Path
P=101325.; CP=1006.; CV=1860.; H0=2501000.; CL=4180.; RDA=287.055
TI=26.; RHI=.55; UA=.8; FLOW=3.; QS=3.; G=1./3600000 # kg/s water vapor injected at Ti

def ps(t): return 610.94*math.exp(17.625*t/(t+243.04))
def w(t,rh):
    p=rh*ps(t); return .621945*p/(P-p)
def h(t,x): return CP*t+x*(H0+CV*t)
def dew(t,rh):
    a=math.log(rh)+17.625*t/(t+243.04); return 243.04*a/(17.625-a)
def mass(t,rh,flow): return (P-rh*ps(t))/(RDA*(t+273.15))*flow/3600

def load(t,rh,ua=UA,flow=FLOW,ti=TI,rhi=RHI,qs=QS,g=G):
    wi,wo=w(ti,rhi),w(t,rh); m=mass(t,rh,flow)
    wall=ua*(t-ti); vent=m*(CP+CV*wo)*(t-ti)
    water=m*(wo-wi)+g # positive condensate or other extraction, negative add liquid
    latent=water*(H0+(CV-CL)*ti)
    q=wall+vent+qs+latent # positive heat extraction, negative heat addition
    # independent enthalpy balance with vapor source and net liquid extraction
    q2=wall+qs+m*(h(t,wo)-h(ti,wi))+g*(H0+CV*ti)-water*CL*ti
    assert abs(q-q2)<1e-9
    return dict(out_C=t,out_RH=rh,UA_W_K=ua,flow_m3_h=flow,wall_W=wall,vent_sensible_W=vent,internal_W=qs,water_remove_g_h=water*3600000,latent_W=latent,net_extract_W=q,out_dew_C=dew(t,rh))

def bisect(f,a,b):
    fa=f(a); fb=f(b)
    if fa*fb>0: return None
    for _ in range(65):
        mid=(a+b)/2; fm=f(mid)
        if fa*fm<=0: b=mid
        else: a=mid; fa=fm
    return (a+b)/2

COEFF=((.013345,-5.37574e-5,7.42731e-7,-1.27141e-9),(2.08317,-1.98763e-2,8.53832e-5,-9.03143e-8),(.476218,-3.89821e-6,-8.64864e-6,2.20869e-8))
def prop(c,tc,th):
    # exact interval average of polynomial (stable even at zero temperature difference)
    return sum(a*sum(th**(n-j)*tc**j for j in range(n+1))/(n+1) for n,a in enumerate(c))
def tec(tc,th,i):
    s,r,k=[prop(c,tc,th)*127/71 for c in COEFF] # hypothetical 127-couple 6A equivalent
    q=s*tc*i-.5*i*i*r-k*(th-tc); p=i*(s*(th-tc)+i*r)
    return q,p

def tec_target(q,ta,ts,rc,rh):
    tc=ts+273.15-rc*q; ambient=ta+273.15
    def eval_i(i):
        th=bisect(lambda th: th-ambient-rh*(q+tec(tc,th,i)[1]),ambient,ambient+100)
        if th is None: return None
        qc,p=tec(tc,th,i)
        return qc-q,p,th
    prev=0.; a=eval_i(prev)
    for j in range(1,601):
        i=j/100.; b=eval_i(i)
        if b is not None and a is not None and a[0]<=0<=b[0]:
            ii=bisect(lambda x: eval_i(x)[0],prev,i); _,p,th=eval_i(ii)
            return dict(target_W=q,ambient_C=ta,surface_C=ts,cold_R_K_W=rc,hot_R_K_W=rh,feasible=True,current_A=ii,input_W=p,hot_C=th-273.15,cold_C=tc-273.15,COP=q/p,hot_reject_W=q+p)
        prev=i; a=b
    return dict(target_W=q,ambient_C=ta,surface_C=ts,cold_R_K_W=rc,hot_R_K_W=rh,feasible=False)

def out(name,rows):
    fields=list(dict.fromkeys(k for row in rows for k in row))
    with (Path(__file__).parent/name).open('w',newline='',encoding='utf-8-sig') as f:
        writer=csv.DictWriter(f,fieldnames=fields);writer.writeheader();writer.writerows(rows)
    for r in rows: print({k:round(v,3) if isinstance(v,float) else v for k,v in r.items()})

def main():
    scenarios=[(10,.4),(26,.55),(35,.3),(35,.7),(40,.7)]
    out('loads.csv',[load(t,r) for t,r in scenarios])
    out('sensitivity.csv',[load(35,.7,u,f) for u in (.4,.8,1.2) for f in (1,3,6)])
    q=load(35,.7)['net_extract_W']; out('tec.csv',[tec_target(q,35,12,.1,r) for r in (.15,.3,.5)]+[tec_target(x,35,26,.25,r) for x in (10,20) for r in (.15,.3,.5)])
    # Balanced recovery, same outside dry-air mass flow; specified effectiveness is hypothetical.
    t,r=35,.7; m=mass(t,r,FLOW); wo,wi=w(t,r),w(TI,RHI)
    recovery=[]
    for es,el in ((0,0),(.6,0),(.6,.6),(.8,.8)):
        ts=TI+(1-es)*(t-TI); ws=wi+(1-el)*(wo-wi)
        water=m*(ws-wi)+G
        q=UA*(t-TI)+m*(CP+CV*ws)*(ts-TI)+QS+water*(H0+(CV-CL)*TI)
        recovery.append(dict(sensible_effectiveness=es,latent_effectiveness=el,supply_C=ts,water_remove_g_h=water*3600000,net_extract_W=q))
    out('recovery.csv',recovery)
    print('target dew',dew(TI,RHI))
    # Ideal isothermal heat lift only, not a complete moist-air separation work bound.
    for q,tc,th in ((18.893,26,35),(49.969,12,35)):
        print('reversible heat lift W',q*(th-tc)/(tc+273.15))
    for rh in (.3,.7):
        td=dew(35,rh); tw=bisect(lambda t:h(t,w(t,1))-h(35,w(35,rh))-(w(t,1)-w(35,rh))*CL*t,0,35)
        # illustrative radiant surface 2K above dew; view factor .5, linearized hr=6 hc=5
        ts=td+2; mrt=(.5*(ts+273.15)**4+.5*(35+273.15)**4)**.25-273.15
        te=(5*35+6*mrt)/11
        print('ambient',rh,'dew',td,'wetbulb',tw,'panel_C',ts,'mrt',mrt,'operative_C',te)
    print('air storage J/K',1.18*.036*1006,'water 0.5kg J/K',.5*4180)
if __name__=='__main__': main()
