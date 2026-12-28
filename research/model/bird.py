"""Lumped bird coupled to a zone. SI units except Celsius."""
from typing import Callable
from dataclasses import dataclass, replace
from zone_model import State, rates, relative_humidity, vapor_enthalpy_j_kg


@dataclass(frozen=True)
class Bird:
    capacity_j_k: float
    net_power_w: float  # metabolic power less exported work
    conductance_w_k: float | Callable[[float], float]  # total dry transfer to a common air/solid node


def derivative(inp, bird, y):
    ta, w, tb = y
    g = bird.conductance_w_k
    if callable(g):
        g = g(ta)
    if bird.capacity_j_k <= 0 or g < 0 or inp.bird_water_kg_s < 0:
        raise ValueError("invalid bird parameters")
    if inp.bird_dry_heat_w != 0:
        raise ValueError("remove prescribed heat before coupling")
    if relative_humidity(ta, w, inp.pressure_pa) >= 1:
        raise ValueError("condensation unsupported")
    dry = g * (tb - ta)
    evap = inp.bird_water_kg_s * (
        vapor_enthalpy_j_kg(tb) - 4180 * tb)
    z = rates(replace(inp, bird_dry_heat_w=dry, bird_vapor_temp_c=tb), State(ta, w))
    if z["exhaust_dry_air_kg_s"] < 0:
        raise ValueError("reverse exhaust unsupported")
    return (z["dtemp_c_s"], z["dw_s"],
            (bird.net_power_w - dry - evap) / bird.capacity_j_k)


def step(inp, bird, y, dt):
    """Advance air temperature, humidity ratio and body temperature together."""
    def stage(k, scale):
        return derivative(inp, bird, tuple(a + scale*b for a, b in zip(y, k)))
    a = derivative(inp, bird, y)
    b = stage(a, dt/2)
    c = stage(b, dt/2)
    d = stage(c, dt)
    result = tuple(x + dt*(i+2*j+2*k+l)/6 for x, i, j, k, l in zip(y, a, b, c, d))
    derivative(inp, bird, result)
    return result
