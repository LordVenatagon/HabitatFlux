# Two-zone physical experiment

Run python3 research/model/check_network.py from the repository root. Standard library only. This independent L2 experiment preserves the L1 variable dry-air inventory reference. All inputs here are synthetic, including body parameters. No measurements, species targets or hardware ratings.

## Reproduction and decision

Two 0.3 × 0.2 × 0.3 m cells initially at 25 °C, 50% RH, 101325 Pa. The room steps from 25 to 23 °C at 300 s, radiant boundary 24 °C, loop pressure 0.1 Pa. Zone 0 receives 1 W and a synthetic body, zone 1 is unloaded. Explicit 0.2 s steps for 600 s. Positive differences mean zone 0 is higher.

| Interzone effective area | Room effective area per cell | ΔT K | Δw g/kg dry | ΔCO2 ppm dry |
|---|---|---:|---:|---:|
| 10 cm² | 4 cm² | 1.060 | 0.0395 | 75.8 |
| 40 cm² | 4 cm² | 0.795 | 0.0166 | 31.5 |

Varying power, conductance, vapor coefficient and oxygen uptake independently by ±25% (16 corners per opening) gives ΔT 1.000–1.121 vs 0.753–0.837 K. This is a stress test, not a statistical interval. More mixing reduces contrast here. It does not establish adequate outdoor air or preference. Room exchange also changes with density. Repeat with measured matched room flows before attributing differences to mixing alone.

Separate empty-cell tests step both room and radiant temperatures to −20, 0, 10, 35 and 60 °C at 30% and 70% RH. At 60 °C/70% RH the model temporarily stores 0.512 g/kg dry as bulk condensate (peak). Large density changes make these numerical stress cases only.

## Closures and limitations

- Room is a prescribed boundary supplied every step. Pressure affects vapor and buoyancy calculations. No barometric work. Below freezing RH refers to ice. Saturation uses the repository liquid approximation and an engineering ice proxy 610.94 exp(22.46 T/(272.62+T)) Pa.
- Rectangular lumped zones use effective exposed area 2(xy+xz+yz) each. No shared-wall conduction or resolved jets. Effective loop areas combine inlet/outlet restrictions. Balanced flow per direction is 0.62 A sqrt(2 |Δp + g H Δρ| / 1.18) plus imposed balanced volume flow. Speed is a section average proxy. No wind field or pressure network solution.
- Fixed reference dry inventory 1.18 V kg, small density variation approximation. Exchange transports vapor, enthalpy and dry mole fractions. O2, CO2 and a passive tracer use dilute sources in mol/s with background gas balancing the dry inventory. No chemical reactions or particle removal.
- Air enthalpy includes retained droplets/ice. Saturation partition solves enthalpy at fixed total water, including partial freezing at 0 °C. Wall conduction, longwave boundary radiation, air convection and body radiation feed a separate wall store. Film mass flux scales with vapor pressure difference, reversible bound water relaxes over 600 s. No fog transport, drainage, frost resistance or extra adsorption enthalpy. All coefficients are trial assumptions.
- Synthetic body heat balance subtracts dry convection, radiation and evaporation from metabolic power. Equal liquid replacement at body temperature is an external input. Evaporation depends on vapor deficit and a trial temperature feedback. Oxygen uptake and respiratory quotient are independent stress inputs. No inferred physiological response or validated body-temperature prediction.
- heat in W, vapor in kg/s at local air temperature, tracer in mol/s and forced flow in m³/s. Positive sources enter air. Outputs include integrated external energy J and water kg, both room flows and internal flow m³/s. Use time refinement for each new scenario. Tests cover analytic dilution, closed species, equilibrium, heat pulse, stack cancellation, wall phase cycle, fog, invalid states, boundary steps, source sensitivity and coupled refinement. Energy and water residual limits 1e-6 J and 1e-12 kg check arithmetic only.

## Next falsification

Empty fixture only. Co-locate then swap probes. Measure separate room and interzone exchange by tracer decay, wall temperature, both zone temperatures and humidity ratios, local velocity and metered dummy heat/water sources. Fit one opening and hold out another with reversed trial order. Compare predicted time series, peak error and paired contrasts against propagated calibration and repeat uncertainty. Reject the closure if observed contrasts disagree beyond that uncertainty. Unresolved differences remain inconclusive. No device sizing until validated.
