# Three-dimensional transient ventilation experiment

Python 3, NumPy and SciPy. Run from research/model:

    python -m unittest check_network check_spatial check_plume
    python compare_plume.py
    python split_test.py

## What changed

A MAC staggered grid advances explicit conservative upwind momentum with viscosity, thermal and vapor buoyancy, and a Neumann pressure projection using cosine transforms. Prescribed normal fluxes, zero tangential inlet speed, tangential wall friction and convective tangential outflow. Scalar transport uses the projected face velocities, upwind advection and centered diffusion. Variables are moist enthalpy, humidity ratio, dry O2 and CO2 mole fractions, elapsed age and normalized tracer. Initial age zero gives a finite-horizon age, not steady local mean age.

Floor and ceiling store energy and liquid film. Outside conduction 2 W/m²/K, inside convection 3 W/m²/K, surface vapor exchange 2e-8 kg/(s m² Pa), wall storage 2500 J/(m² K). Other walls adiabatic. Optional synthetic body follows the two-zone source equations with radiation shared over floor and ceiling. No blockage or resolved feathers. Body heat and evaporation respond to local fields. O2 uptake and respiratory quotient are prescribed. The wet wall test checks closed accounting with gas exchange, body, vapor and condensate together.

## Matched synthetic experiment

0.6 × 0.3 × 0.2 m, 25 °C, 50% RH, 101325 Pa, 3 m³/h, initial tracer 1 everywhere, clean inflow. Start with a projected potential field. Full-depth outlet centered at 80% height on right. Left inlet height 60 mm centered at 80% or 20%, or two 30 mm openings at these centers with equal prescribed supply. Same total area. A 0.2 W dummy heater occupies A. Probe boxes span 40–60% of length and middle half depth, A at 10–30% and B at 70–90% height. Effective kinematic viscosity and scalar diffusivity both 1e-4 m²/s, uncalibrated. All results below exclude optional body.

60 s residual tracer fraction, 40 × 20 × 13 cells, 0.025 s steps:

| Supply | A | B | A temperature rise K | B temperature rise K |
|---|---:|---:|---:|---:|
| High | 0.14836 | 0.01445 | 0.563 | 0.00007 |
| Low | 0.02767 | 0.41119 | 0.252 | 0.02463 |
| Split | 0.01844 | 0.04033 | 0.352 | 0.00016 |

Split supply reduced the larger of the two probe residuals on all three grids and in the two additional coarse-grid coefficient cases (both coefficients halved or doubled). Its worst cell still retained 0.67932. The two probes miss slow regions. No whole-volume guarantee. The result depends on equal division, which a real plenum may not deliver.

## Error and model discrimination

For split supply the larger probe residual changed from 0.05933 to 0.04479 to 0.04033 at n=10,15,20. The coarse grids spread slot momentum across fractional faces. At n=10 changing both coefficients to 5e-5 raised that residual to 0.12470. In the high single inlet case halving the time step from 0.05 to 0.025 s at n=10 changed A residual by 0.000063. With gravity disabled at 0.05 s it rose from 0.13249 to 0.32343. Disabling momentum advection instead yielded 0.03346. Results are sensitive to closure and grid, not quantitatively converged. The body variant and ablations are separate diagnostics.

The 14 paired-layout runs and 9 split/sensitivity runs require energy residual below 1e-6 J, other inventory residuals below 1e-9 in mass-weighted units and final divergence below 1e-9 /s. Independent tests include hydrostatic balance, projection idempotence, buoyancy sign, still-air age, exact initial tracer exit and timestep rejection.

## Limits and falsification

Small density variations only. No turbulence validation, frost, bulk fog, perching structures, moving bodies or fan curve. Reject fog and frozen-wall cases here. Keep the two-zone phase experiment for separate stress tests. No full-range 3-D performance claim.

Use an empty fixture. Meter total supply and each branch. Measure dummy source power, inlet profile, wall temperature and local tracer decay with synchronized probes at A, B and near corners. Randomize layout order and exchange probes. Fit coefficients on one single-slot layout, reserve split supply and the other layout for blind predictions. Compare full decay curves, 60 s residuals and peak errors with calibration and replicate uncertainty. Reject the proposed advantage if the worst probe contrast reverses outside uncertainty. Check whole-volume slow regions separately before selecting geometry.
