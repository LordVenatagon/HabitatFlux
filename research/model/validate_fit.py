"""Read new traverses only after selecting and freezing the center fit."""
from pathlib import Path
import csv
import numpy as np
from identify import fit,load,loss
from score_wall import evaluate,observations,OBS


def holdouts():
    with Path(__file__).with_name('held_profiles.csv').open() as f:
        data = list(csv.DictReader(f))
    for height in (.3,.7):
        yield height,tuple([(float(r['x_mm']),float(r['value'])) for r in data
                            if float(r['height'])==height and r['component']==kind]
                           for kind in ('mt','mv'))


def jackknife(tags):
    cache = {tag:load(tag) for tag in tags}
    for part in range(6):
        data = [[(x,v) for x,v in series if int(6*x/76)!=part] for series in OBS]
        def cost(tag):
            t,v = evaluate(cache[tag],.5,data)
            return loss(t[0],v[0])
        yield min(tags,key=cost)


def scores(winner):
    tags = ['fit_15_0',winner]
    for label,profiles in [('fit',[(.5,OBS)]),('new',holdouts()),('prior',observations())]:
        for y,data in profiles:
            for tag in tags:
                t,v = evaluate(load(tag),y,data)
                yield [label,y,tag,t[0],v[0],v[1],v[2],abs(v[1]-v[2]),t[3],v[3]]


if __name__=='__main__':
    ranking = fit()
    winner = ranking[0][0]
    print('selected',winner,'leave-strip-out',list(jackknife([r[0] for r in ranking])))
    with open('validation.csv','w',newline='') as f:
        writer = csv.writer(f,lineterminator='\n')
        writer.writerow('split height case T_MAE V_MAE peak_V measured_peak peak_error T_drift V_drift'.split())
        writer.writerows(scores(winner))
