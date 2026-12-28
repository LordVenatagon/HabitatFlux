"""Repeat the fixed pair at higher cross-gap resolution and smaller dt."""
from identify import load,fit
from validate_fit import holdouts,observations
from wall_study import run
from score_wall import evaluate,OBS
from concurrent.futures import ProcessPoolExecutor
import csv


if __name__=='__main__':
    choice = fit()[0]
    jobs = [(tag+'_fine',32,121,.005,False,nu,cap)
            for tag,nu,cap in [('fit_15_0',1.5e-5,0),choice[:3]]]
    with ProcessPoolExecutor(2) as pool:
        results = list(pool.map(run,jobs))
    with open('refined.csv','w',newline='') as f:
        w = csv.writer(f,lineterminator='\n')
        w.writerow('case height T_MAE V_MAE peak_V measured_peak'.split())
        for tag,_ in results:
            history = load(tag)
            for y,obs in [(.5,OBS),*holdouts(),*observations()]:
                t,v = evaluate(history,y,obs)
                w.writerow([tag,y,t[0],v[0],v[1],v[2]])
