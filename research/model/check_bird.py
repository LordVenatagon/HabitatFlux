"""Eto et al. 2017 supplementary means at nominal RH 40%."""
from dataclasses import replace
from math import exp
from bird import Bird, derivative, step
from run_reference_case import reference_inputs
from zone_model import humidity_ratio, relative_humidity, H_FG_0, CP_V

# Ta, Tb, mass (g), VO2 (ml/g/h), EWL (mg/g/h)
DATA = [(25, 38.1, 29.2, 1.9, 1.5), (20, 37.6, 29.2, 2.6, 1.3),
        (30, 39.3, 27.3, 2.0, 2.3)]


def loads(row, oxygen_j_ml):
    _, _, mass, oxygen, water = row
    return mass*oxygen*oxygen_j_ml/3600, mass*water*1e-6/3600


def compare(oxygen_j_ml):
    # Assume vapor exits at Tb for both calibration and forward prediction.
    power, water = loads(DATA[0], oxygen_j_ml)
    slope = 4180 - CP_V
    g = (power - water*(H_FG_0 - slope*38.1))/(38.1-25)
    print("J/ml", oxygen_j_ml, "G W/K", g)
    for row in DATA:
        ta, measured = row[:2]
        p, e = loads(row, oxygen_j_ml)
        predicted = (p + g*ta - e*H_FG_0)/(g - e*slope)
        print("Ta, predicted Tb, observed Tb, error K", ta, predicted, measured,
              predicted-measured)
    return Bird(100, power, g)


def run(inp, bird, initial, seconds, dt):
    y = initial
    for _ in range(seconds//dt):
        y = step(inp, bird, y, dt)
    return y


if __name__ == "__main__":
    for coefficient in (19, 21):
        compare(coefficient)
    bird = compare(20)
    inp = reference_inputs()
    y = (25, humidity_ratio(25, .4), 38.1)
    # With no evaporation, no metabolic input and G=0, body stays fixed.
    dry = replace(inp, bird_water_kg_s=0)
    assert run(dry, Bird(100, 0, 0), y, 60, 1) == y
    # Prescribed bath: suppress air temperature changes at every stage via a very large
    # thermal capacity (temperature change bounded by 60*0.3/1e14 K).
    bath = replace(dry, solid_heat_capacity_j_k=1e14)
    b = Bird(10, 0, .02)
    assert abs(run(bath, b, y, 60, 1)[2] - (25+13.1*exp(-.12))) < 1e-10
    hot = inp
    # Independent simplified cp balance after eliminating exhaust and dw.
    from zone_model import dry_air_mass_kg, State, CP_DA
    da, dw, db = derivative(hot, bird, y)
    m = dry_air_mass_kg(hot, State(*y[:2]))
    assert abs(m*dw - hot.bird_water_kg_s) < 1e-18
    assert abs(m*(CP_DA+y[1]*CP_V)*da + bird.capacity_j_k*db
               + m*dw*(H_FG_0+CP_V*25-4180*y[2])-bird.net_power_w) < 1e-12
    states = [run(hot, bird, y, 40, dt) for dt in (4, 2, 1)]
    for a, b, c in zip(*states):
        ratio = abs((a-b)/(b-c))
        print("halving ratio", ratio)
        assert 12 < ratio < 22
    ta, w, tb = run(hot, bird, y, 3600, 1)
    print("1h air C, RH %, body C", ta, 100*relative_humidity(ta, w), tb)
