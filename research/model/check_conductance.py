"""Eto et al. 2017, supplement 10.6084/m9.figshare.5576827.v1.
Columns: nominal RH %, air C, body C, g, mL O2/g/h, mg H2O/g/h.
"""
from statistics import mean
from dataclasses import replace
from bird import Bird, derivative
from check_bird import loads, run
from run_reference_case import reference_inputs
from zone_model import H_FG_0, CP_V, humidity_ratio

ROWS = [
    (20,20,37.7,29.8,2.6,1.1), (40,20,37.6,29.2,2.6,1.3),
    (60,20,37.2,29.9,2.6,1.5), (80,20,37.2,30.2,2.6,1.2),
    (20,25,38.6,29.0,2.0,1.6), (40,25,38.1,29.2,1.9,1.5),
    (60,25,38.4,28.6,2.0,1.5), (80,25,37.6,29.9,1.9,1.0),
    (20,30,39.1,26.9,2.3,2.4), (40,30,39.3,27.3,2.0,2.3),
    (60,30,39.0,26.8,2.3,2.3), (80,30,38.7,26.5,2.2,2.1),
]
SLOPE = 4180 - CP_V


def infer(row, oxygen):
    ta, tb = row[1:3]
    p, e = loads(row[1:], oxygen)
    return (p - e*(H_FG_0 - SLOPE*tb))/(tb-ta)


def fit(training, oxygen):
    return {t: mean(infer(r, oxygen) for r in training if r[1] == t)
            for t in sorted({r[1] for r in training})}


def interpolate(table, ta):
    if not min(table) <= ta <= max(table):
        raise ValueError("outside calibrated air temperatures")
    lo = max(t for t in table if t <= ta)
    hi = min(t for t in table if t >= ta)
    if lo == hi:
        return table[lo]
    return table[lo] + (ta-lo)*(table[hi]-table[lo])/(hi-lo)


def error(row, g, oxygen):
    ta, tb = row[1:3]
    p, e = loads(row[1:], oxygen)
    predicted = (p + g*ta - e*H_FG_0)/(g - e*SLOPE)
    return abs(predicted-tb)


def compare(oxygen):
    scores = {k: [] for k in ('constant', 'at_25', 'variable', 'midpoint')}
    for row in ROWS:
        rh, ta = row[:2]
        train = [r for r in ROWS if r[0] != rh]
        table = fit(train, oxygen)
        for key, g in [('constant', mean(table.values())), ('at_25', table[25]),
                       ('variable', table[ta])]:
            scores[key].append(error(row, g, oxygen))
        if ta == 25:
            endpoints = fit([r for r in train if r[1] != 25], oxygen)
            scores['midpoint'].append(error(row, interpolate(endpoints, ta), oxygen))
    print(oxygen, 'J/ml, G W/K', fit(ROWS, oxygen))
    for key, errors in scores.items():
        print(key, len(errors), 'MAE, max K', mean(errors), max(errors))
    print('25 C same-temperature MAE', mean(scores['variable'][4:8]))


if __name__ == '__main__':
    for oxygen in (19, 20, 21):
        compare(oxygen)
    table = fit(ROWS, 20)
    for t in table:
        assert interpolate(table, t) == table[t]
    for t in (19.99, 30.01):
        try:
            interpolate(table, t)
        except ValueError:
            continue
        raise AssertionError('extrapolation')
    inp = reference_inputs()
    y = (25, humidity_ratio(25, .4), 38.1)
    bird = Bird(100, loads(ROWS[5][1:], 20)[0], lambda t: interpolate(table, t))
    fixed = replace(bird, conductance_w_k=table[25])
    assert derivative(inp, bird, y) == derivative(inp, fixed, y)
    states = [run(inp, bird, y, 40, dt) for dt in (4, 2, 1)]
    for a, b, c in zip(*states):
        assert 12 < abs((a-b)/(b-c)) < 22
    print('1h synthetic air C, w, body C', run(inp, bird, y, 3600, 1))
