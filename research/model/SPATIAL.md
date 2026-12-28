# Spatial screening experiment

Run python3 research/model/spatial.py and python3 research/model/check_spatial.py with NumPy and SciPy (optional for this experiment only). No hardware data. This is a standalone steady 2-D comparator, not the transient L2 solver.

## Matched-flow test

Synthetic 0.6 × 0.3 × 0.2 m rectangle, depth averaged. Left inlet and right exhaust have uniform prescribed normal speeds across their slots. Exhaust stays at 70–90% height. Inlet is high (70–90%) or low (10–30%). Both cases have 3 m³/h exchange, nominal volume/flow 43.2 s. Average over 40–60% of length and the lower (A) or upper (B) height band. A receives 0.2 W uniformly, top and bottom lose heat to the inlet reference at 2 W/(m² K).

| Inlet | Probe | Speed m/s | Local mean age s | Temperature rise K |
|---|---|---:|---:|---:|
| High | A | 0.01229 | 31.35 | 0.436 |
| Low | A | 0.01395 | 16.74 | 0.389 |
| High | B | 0.01553 | 16.21 | 0.00013 |
| Low | B | 0.01395 | 29.21 | 0.00041 |

At 160 × 80 cells, moving the inlet down reduces age at A but increases it at B. Age is mean elapsed time since entry, not a pollutant concentration or an air quality target. With 80 × 40 cells the direction persists for all 27 combinations of 1/3/6 m³/h, 0.2/0.3/0.45 m height and 1e−5/1e−4/1e−3 m²/s effective diffusivity. These are sensitivity scenarios, not confidence intervals. Magnitudes depend strongly on the closure.

## Method and limits

Uniform linear resistance u = −M grad p and divergence-free flow. Fix one gauge pressure. M sets pressure scale only for these prescribed fluxes. Other walls are impermeable. Conservative face fluxes drive upwind advection and centered diffusion of age (unit source) and temperature rise (volumetric heat capacity 1187.08 J/m³/K). Inflow age and rise are zero, outflow carries the local values, no diffusive boundary flux. No jet inertia, resolved turbulence, buoyancy, wet surfaces, body feedback or 3-D obstacles. Numerical diffusion matters, particularly at low mixing. Do not size fans or choose a layout from these numbers.

Tests check uniform plug flow, pressure slope, outlet age, reflection, nonnegativity, local continuity, global age and energy balance. From 80 × 40 to 160 × 80 the largest reference probe changes are below 0.2 s, 0.01 K and 0.0001 m/s. This does not resolve the tiny B temperature signal.

Next test an empty fixture with matched measured flow, identical heat input and swapped probes. Compare local velocity vectors and normalized tracer decay integrals after uniform initialization with clean supply. Account for sensor lag and repeat uncertainty. Reject the spatial closure if either age contrast reverses beyond uncertainty. Check jet momentum before transferring to open air.
