"""Run a clearly labeled paper-anchored, hypothetical one-zone case."""

import csv
from pathlib import Path

from zone_model import Inputs, P_ATM, R_DA, saturation_pressure_pa, simulate


def dry_air_flow_from_m3_h(flow_m3_h, temp_c, rh, pressure_pa=P_ATM):
    p_v = rh * saturation_pressure_pa(temp_c)
    rho_da = (pressure_pa - p_v) / (R_DA * (temp_c + 273.15))
    return rho_da * flow_m3_h / 3600.0


def reference_inputs():
    # Eto et al. (2017), 25 C, nominal RH 40%: 29.2 g group-mean mass
    # times 1.5 mg g-1 h-1 group-mean EWL. This is an approximate product,
    # not a published individual flux or an all-day pet profile.
    bird_mass_g = 29.2
    ewl_mg_g_h = 1.5
    bird_water_kg_s = bird_mass_g * ewl_mg_g_h * 1e-6 / 3600.0

    # Enclosure volume, UA and airflow are hypothetical engineering inputs
    # from the R01 example. No solid thermal storage is supplied here.
    flow_m3_h = 3.0
    return Inputs(
        volume_m3=0.036,
        pressure_pa=P_ATM,
        initial_temp_c=25.0,
        initial_rh=0.40,
        inlet_temp_c=25.0,
        inlet_rh=0.40,
        inlet_dry_air_kg_s=dry_air_flow_from_m3_h(flow_m3_h, 25.0, 0.40),
        envelope_ua_w_k=0.8,
        envelope_temp_c=25.0,
        solid_heat_capacity_j_k=0.0,
        bird_dry_heat_w=0.0,  # unknown in the cited parrot evidence
        other_dry_heat_w=0.0,
        bird_water_kg_s=bird_water_kg_s,
        bird_vapor_temp_c=25.0,  # interface-temperature assumption
    )


def main():
    inp = reference_inputs()
    rows = simulate(inp, duration_s=3600.0, dt_s=1.0)
    out = Path(__file__).parent / "results" / "reference_case.csv"
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(f"wrote {len(rows)} rows to {out}")
    print("initial", rows[0])
    print("final", rows[-1])
    print(f"bird EWL input = {inp.bird_water_kg_s * 3.6e6:.4f} g/h")


if __name__ == "__main__":
    main()
