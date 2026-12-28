"""One-zone, constant-pressure bird-enclosure heat/moisture model.

The bird is an evidence-indexed boundary source. This module does not infer
bird sensible heat from metabolic rate and does not predict bird preference.
Standard-library only.
"""

from dataclasses import dataclass
import math


R_DA = 287.055          # J kg-1 K-1
R_V = 461.5             # J kg-1 K-1
EPSILON = R_DA / R_V
CP_DA = 1006.0          # J kg-1 dry air K-1
CP_V = 1860.0           # J kg-1 water vapor K-1
CV_DA = CP_DA - R_DA
CV_V = CP_V - R_V
H_FG_0 = 2_501_000.0    # J kg-1, vapor enthalpy relative to liquid water at 0 C
P_ATM = 101_325.0       # Pa


def saturation_pressure_pa(t_c):
    """Magnus saturation pressure over liquid water, engineering range."""
    return 610.94 * math.exp(17.625 * t_c / (t_c + 243.04))


def humidity_ratio(t_c, rh, pressure_pa=P_ATM):
    if not 0.0 <= rh < 1.0:
        raise ValueError("RH must be in [0, 1) for this no-condensation model")
    p_v = rh * saturation_pressure_pa(t_c)
    return EPSILON * p_v / (pressure_pa - p_v)


def relative_humidity(t_c, w, pressure_pa=P_ATM):
    p_v = pressure_pa * w / (EPSILON + w)
    return p_v / saturation_pressure_pa(t_c)


def moist_air_enthalpy_j_kg_da(t_c, w):
    """Moist-air enthalpy per kg dry air, reference liquid water at 0 C."""
    return CP_DA * t_c + w * (H_FG_0 + CP_V * t_c)


def vapor_enthalpy_j_kg(t_c):
    return H_FG_0 + CP_V * t_c


def moist_air_internal_energy_j_kg_da(t_c, w):
    """Internal energy using a reference consistent with h-u=R*T_K."""
    return (
        CV_DA * t_c - R_DA * 273.15
        + w * (H_FG_0 + CV_V * t_c - R_V * 273.15)
    )


def vapor_internal_energy_j_kg(t_c):
    return H_FG_0 + CV_V * t_c - R_V * 273.15


@dataclass(frozen=True)
class Inputs:
    volume_m3: float
    pressure_pa: float
    initial_temp_c: float
    initial_rh: float
    inlet_temp_c: float
    inlet_rh: float
    inlet_dry_air_kg_s: float
    envelope_ua_w_k: float
    envelope_temp_c: float
    solid_heat_capacity_j_k: float
    bird_dry_heat_w: float
    other_dry_heat_w: float
    bird_water_kg_s: float
    bird_vapor_temp_c: float


@dataclass(frozen=True)
class State:
    temp_c: float
    humidity_ratio: float


def dry_air_mass_kg(inp, state):
    """Dry-air inventory at fixed pressure and fixed zone volume."""
    t_k = state.temp_c + 273.15
    w = state.humidity_ratio
    return (inp.pressure_pa * inp.volume_m3 / (R_DA * t_k)) / (1.0 + w / EPSILON)


def rates(inp, state):
    """Return dT/dt, dw/dt, source terms and implied exhaust flow.

    Ventilation is specified as dry-air inflow. Exhaust flow follows from
    fixed pressure/volume dry-air inventory continuity.
    """
    if state.temp_c <= -273.15 or state.humidity_ratio < 0:
        raise ValueError("state is outside the model domain")
    m_da = dry_air_mass_kg(inp, state)
    w_in = humidity_ratio(inp.inlet_temp_c, inp.inlet_rh, inp.pressure_pa)
    h_zone = moist_air_enthalpy_j_kg_da(state.temp_c, state.humidity_ratio)
    h_in = moist_air_enthalpy_j_kg_da(inp.inlet_temp_c, w_in)
    w_dot = (
        inp.inlet_dry_air_kg_s * (w_in - state.humidity_ratio)
        + inp.bird_water_kg_s
    ) / m_da
    t_k = state.temp_c + 273.15
    u_zone = moist_air_internal_energy_j_kg_da(
        state.temp_c, state.humidity_ratio)
    u_vapor = vapor_internal_energy_j_kg(state.temp_c)
    energy_transport_rate = (
        inp.inlet_dry_air_kg_s * (h_in - h_zone)
        + inp.envelope_ua_w_k * (inp.envelope_temp_c - state.temp_c)
        + inp.bird_dry_heat_w
        + inp.other_dry_heat_w
        + inp.bird_water_kg_s * vapor_enthalpy_j_kg(inp.bird_vapor_temp_c)
    )
    # At fixed pressure and volume, Mda changes with T and w. The outlet
    # enthalpy term and stored internal energy must therefore be coupled.
    r_mix = R_DA + state.humidity_ratio * R_V
    thermal_capacity = (
        inp.solid_heat_capacity_j_k
        + m_da * (CV_DA + state.humidity_ratio * CV_V)
        + m_da * r_mix
    )
    vapor_capacity = (
        m_da * u_vapor
        + m_da * r_mix * t_k / (EPSILON + state.humidity_ratio)
    )
    t_dot = (
        energy_transport_rate - vapor_capacity * w_dot
    ) / thermal_capacity
    # dMda/dt from the fixed-P, fixed-V ideal-gas inventory.
    m_dot = -m_da * (
        t_dot / t_k + w_dot / (EPSILON + state.humidity_ratio)
    )
    exhaust_dry_air = inp.inlet_dry_air_kg_s - m_dot
    return {
        "dtemp_c_s": t_dot,
        "dw_s": w_dot,
        "dry_air_mass_kg": m_da,
        "exhaust_dry_air_kg_s": exhaust_dry_air,
        "energy_transport_rate_w": energy_transport_rate,
    }


def _add(state, k, scale):
    return State(state.temp_c + scale * k["dtemp_c_s"],
                 state.humidity_ratio + scale * k["dw_s"])


def rk4_step(inp, state, dt_s):
    k1 = rates(inp, state)
    k2 = rates(inp, _add(state, k1, dt_s / 2))
    k3 = rates(inp, _add(state, k2, dt_s / 2))
    k4 = rates(inp, _add(state, k3, dt_s))
    result = State(
        state.temp_c + dt_s / 6 * (
            k1["dtemp_c_s"] + 2*k2["dtemp_c_s"] +
            2*k3["dtemp_c_s"] + k4["dtemp_c_s"]),
        state.humidity_ratio + dt_s / 6 * (
            k1["dw_s"] + 2*k2["dw_s"] +
            2*k3["dw_s"] + k4["dw_s"]),
    )
    if result.humidity_ratio < 0:
        raise ValueError("time step produced negative water vapor")
    return result


def simulate(inp, duration_s, dt_s):
    if duration_s < 0 or dt_s <= 0:
        raise ValueError("duration must be nonnegative and dt positive")
    state = State(inp.initial_temp_c,
                  humidity_ratio(inp.initial_temp_c, inp.initial_rh,
                                 inp.pressure_pa))
    rows = []
    steps = int(round(duration_s / dt_s))
    if not math.isclose(steps * dt_s, duration_s, rel_tol=0, abs_tol=1e-8):
        raise ValueError("duration must be an integer multiple of dt")
    for i in range(steps + 1):
        r = rates(inp, state)
        rh = relative_humidity(state.temp_c, state.humidity_ratio,
                               inp.pressure_pa)
        if rh >= 1:
            raise ValueError("supersaturation reached; condensation physics is absent")
        rows.append({
            "time_s": i * dt_s,
            "temp_c": state.temp_c,
            "humidity_ratio_kg_kg_da": state.humidity_ratio,
            "rh": rh,
            "dry_air_mass_kg": r["dry_air_mass_kg"],
            "exhaust_dry_air_kg_s": r["exhaust_dry_air_kg_s"],
        })
        if i < steps:
            state = rk4_step(inp, state, dt_s)
    return rows
