"""Analytical and numerical checks for zone_model.py; no animal tests."""

import math
import unittest

from zone_model import (
    Inputs, State, humidity_ratio,
    moist_air_enthalpy_j_kg_da, moist_air_internal_energy_j_kg_da,
    rates, simulate, vapor_internal_energy_j_kg,
)


def base_inputs(**changes):
    values = dict(
        volume_m3=0.036,
        pressure_pa=101325.0,
        initial_temp_c=25.0,
        initial_rh=0.40,
        inlet_temp_c=25.0,
        inlet_rh=0.40,
        inlet_dry_air_kg_s=0.0,
        envelope_ua_w_k=0.0,
        envelope_temp_c=25.0,
        solid_heat_capacity_j_k=0.0,
        bird_dry_heat_w=0.0,
        other_dry_heat_w=0.0,
        bird_water_kg_s=0.0,
        bird_vapor_temp_c=25.0,
    )
    values.update(changes)
    return Inputs(**values)


class ModelChecks(unittest.TestCase):
    def test_uniform_source_free_state_is_stationary(self):
        inp = base_inputs()
        state = State(25.0, humidity_ratio(25.0, 0.40))
        r = rates(inp, state)
        self.assertAlmostEqual(r["dtemp_c_s"], 0.0, places=13)
        self.assertAlmostEqual(r["dw_s"], 0.0, places=18)

    def test_vapor_added_at_zone_temperature_has_no_spurious_temperature_jump(self):
        inp = base_inputs(bird_water_kg_s=1e-8)
        state = State(25.0, humidity_ratio(25.0, 0.40))
        self.assertAlmostEqual(rates(inp, state)["dtemp_c_s"], 0.0, places=12)

    def test_steady_vapor_balance_matches_closed_form(self):
        flow = 0.0005
        source = 1e-8
        inp = base_inputs(inlet_dry_air_kg_s=flow, bird_water_kg_s=source)
        expected_w = humidity_ratio(25.0, 0.40) + source / flow
        rows = simulate(inp, duration_s=1800.0, dt_s=2.0)
        self.assertAlmostEqual(rows[-1]["humidity_ratio_kg_kg_da"],
                               expected_w, delta=1e-10)
        self.assertAlmostEqual(rows[-1]["temp_c"], 25.0, delta=1e-9)

    def test_total_energy_derivative_equals_boundary_fluxes(self):
        inp = base_inputs(
            inlet_dry_air_kg_s=0.0004,
            inlet_temp_c=30.0,
            inlet_rh=0.30,
            envelope_ua_w_k=0.8,
            envelope_temp_c=20.0,
            solid_heat_capacity_j_k=120.0,
            bird_dry_heat_w=0.7,
            bird_water_kg_s=8e-9,
            bird_vapor_temp_c=38.0,
        )
        state = State(26.0, humidity_ratio(26.0, 0.50))
        r = rates(inp, state)
        m = r["dry_air_mass_kg"]
        mdot = inp.inlet_dry_air_kg_s - r["exhaust_dry_air_kg_s"]
        tdot, wdot = r["dtemp_c_s"], r["dw_s"]
        dU = (
            (inp.solid_heat_capacity_j_k
             + m * (1006.0 - 287.055
                    + state.humidity_ratio * (1860.0 - 461.5))) * tdot
            + m * vapor_internal_energy_j_kg(state.temp_c) * wdot
            + moist_air_internal_energy_j_kg_da(
                state.temp_c, state.humidity_ratio) * mdot
        )
        w_in = humidity_ratio(inp.inlet_temp_c, inp.inlet_rh)
        rhs = (
        inp.inlet_dry_air_kg_s * moist_air_enthalpy_j_kg_da(
            inp.inlet_temp_c, w_in)
            + inp.envelope_ua_w_k * (inp.envelope_temp_c - state.temp_c)
            + inp.bird_dry_heat_w
            + inp.other_dry_heat_w
            + inp.bird_water_kg_s * (
                2_501_000.0 + 1860.0 * inp.bird_vapor_temp_c)
        )
        # Outlet flow carries zone enthalpy.
        rhs += -r["exhaust_dry_air_kg_s"] * moist_air_enthalpy_j_kg_da(
            state.temp_c, state.humidity_ratio)
        self.assertAlmostEqual(dU, rhs, delta=1e-10)

    def test_dry_air_inventory_and_exhaust_are_nonnegative(self):
        inp = base_inputs(
            inlet_dry_air_kg_s=0.0003,
            envelope_ua_w_k=0.8,
            envelope_temp_c=35.0,
        )
        rows = simulate(inp, duration_s=60.0, dt_s=0.1)
        self.assertTrue(all(r["dry_air_mass_kg"] > 0 for r in rows))
        self.assertTrue(all(r["exhaust_dry_air_kg_s"] >= 0 for r in rows))

    def test_rk4_result_converges_when_time_step_is_halved(self):
        inp = base_inputs(
            inlet_dry_air_kg_s=0.0004,
            inlet_temp_c=30.0,
            inlet_rh=0.30,
            envelope_ua_w_k=0.8,
            envelope_temp_c=20.0,
            solid_heat_capacity_j_k=120.0,
            bird_dry_heat_w=0.7,
            bird_water_kg_s=8e-9,
            bird_vapor_temp_c=38.0,
        )
        coarse = simulate(inp, 60.0, 2.0)[-1]
        fine = simulate(inp, 60.0, 1.0)[-1]
        finer = simulate(inp, 60.0, 0.5)[-1]
        self.assertLess(abs(coarse["temp_c"] - fine["temp_c"]), 1e-7)
        self.assertLess(abs(fine["temp_c"] - finer["temp_c"]), 1e-8)
        self.assertLess(
            abs(fine["humidity_ratio_kg_kg_da"]
                - finer["humidity_ratio_kg_kg_da"]),
            1e-10,
        )


if __name__ == "__main__":
    unittest.main(verbosity=2)
