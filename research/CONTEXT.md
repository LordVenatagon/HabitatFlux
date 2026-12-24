# Research handoff · HF-T01 → HF-T02

## Where work stands

HF-T01 covers conservation laws and model assumptions. HF-T02 asks how heat moves through walls and ventilation. Round 01 provides steady-state calculations for review. No measured enclosure parameters or transient data are included.

The longer path is moisture and airflow (T03–04), functional design, architecture, optimization and manufacturing (T05–08), then prototype and validation (T09–10). Heating, cooling, humidification, dehumidification, fresh air and recirculation interact. Sensing, feedback, fault detection and independent protection remain design goals. The working manufacturing cost target is ≤ CNY 100 at roughly CNY 199 retail. Neither figure is a verified estimate.

## Avian evidence and engineering inputs

Read [the habitat evidence screen](AVIAN-HABITAT.md) before selecting biological requirements. Identify species, life stage and use context. Keep R01 parameters labeled as hypothetical. The first screen provides candidate exposures only. The dry model can proceed independently.

For the empty-box follow-up, compare two inlet layouts at matched measured fresh-air flow, heat input and ambient conditions. Record simultaneous local air speed and temperature at an exposed and a sheltered perch position. Compare local differences with the box mean and instrument uncertainty. Keep this spatial check separate from calibration of the lumped model.

## Product decision

Read the [market comparison](MARKET.md) before proposing a build. Evaluate existing products, room control and passive layout changes against the same use case. Recommend reuse or stopping when those options meet the need. Keep exploratory physics independent of a commercial go-ahead.

## What R01 contains

The six files in [HF-R01](HF-R01/) are the extracted contents of hf_round01 in HabitatFlux_HF_R01.zip. Original ZIP SHA-256 is `594eee9d08bfc79917766f2fe63dce10b1e3c3f16af69b86ef2bce5789dadf91`. [Source notes](HF-R01/README.txt) cite ASHRAE and Ferrotec. The [script](HF-R01/hf_l0.py) uses a Magnus approximation for saturation pressure.

- [Loads](HF-R01/loads.csv) assumes 101325 Pa, 26 °C, 55% RH, UA 0.8 W/K, outdoor air 3 m³/h, 3 W sensible heat and 1 g/h vapor injected at the indoor temperature. RH inputs are fractions. Positive net extraction means cooling. Positive water removal means dehumidification. The 36 L reference volume enters the illustrative storage calculation only.
- [Sensitivity](HF-R01/sensitivity.csv) varies UA and fresh air at 35 °C and 70% RH. Halving UA from 0.8 to 0.4 W/K saves 3.6 W at 3 m³/h. Ventilation requirements remain unresolved. A lower load alone cannot justify reducing fresh air.
- [Thermoelectric screen](HF-R01/tec.csv) finds no solution for the 49.97 W case at a 12 °C surface under the three modeled hot-side resistances. This is a generic module model with a limited current search. No specific part has been tested.
- [Recovery](HF-R01/recovery.csv) assumes balanced flow and hypothetical effectiveness. Leakage, fan power and practical condensate handling remain open.

The −20 to 60 °C outdoor range is a research envelope. Before extending R01 below freezing, define the humidity reference over ice or liquid water and account for frost. The outdoor humidity matrix is still open.

## Next experiment · dry empty-box transient

Implement a small Python model with constant outdoor temperature and measured or explicitly assumed inputs. Isolate sensible heat first. Disable vapor injection and moisture conditioning for this comparison.

    H = UA + m_dot * cp                [W/K]
    C_eff * dT/dt = Q + H * (T_out - T)
    T_inf = T_out + Q / H
    tau = C_eff / H
    T(t) = T_inf + (T_initial - T_inf) * exp(-t / tau)

Use seconds, watts, kg/s and J/K. Use mass flow and specific heat on the same mass basis. Include all internal dissipation in Q. Model power loss as a new segment with continuous temperature and updated Q and airflow if fans stop.

Check zero flow, zero heat, steady state and the 1/e decay after one time constant for H > 0. For H = 0 use the linear energy balance. Compare with the sensible terms of R01 only. Air heat capacity alone omits walls and fixtures.

For calibration, log timestamps, indoor and outdoor temperatures, actual heater power, ventilation flow and fan state. Record box dimensions and materials. Estimate H from a steady heating plateau and C_eff from decay with unchanged airflow. One run identifies combined H only. Measure flow or repeat at different known flows to separate ventilation and wall losses. Predict a held-out run without refitting and report residuals and peak absolute error. If errors track fan state or show multiple decay rates, investigate those effects before adding model complexity.
