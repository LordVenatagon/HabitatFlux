# What can reverse the split-supply result?

Synthetic sensitivity study. Conditions and probe volumes follow [PLUME](PLUME.md). No physical calibration. Keep both the high and split configurations for a blind comparison. A single ranking is unsupported.

## 60 s residuals, fraction of initially uniform tracer

Each entry is the larger of the two probe means. Columns change inlet layout only. The room flow, heater, total nominal slot area and exhaust are fixed.

| Model | High | Split | Low |
|---|---:|---:|---:|
| Fixed coefficients, n=20 | .148 | .040 | .411 |
| Fixed coefficients, n=30 | .159 | .035 | .435 |
| Low viscosity, no eddy stress, n=20 | .161 | .279 | .389 |
| Low viscosity + eddy stress, n=20 | .150 | .289 | .384 |
| Same + lower resistance region | .157 | .144 | .235 |
| Same + upper resistance region | .090 | .583 | .351 |
| Same + both | .111 | .343 | .245 |

The ordering changes already when lowering the base coefficients. Turning on eddy stress alone does not explain the reversal. With eddy stress and no internal resistance, split reduces the spatial mean (.197 to .170) and 95th percentile (.575 to .388) relative to high but increases the worse probe. With upper resistance even the spatial mean favors high (.141 vs .163). No physiological threshold is implied by any of these diagnostics.

## Reproduction

From research/model with NumPy and SciPy, set OPENBLAS_NUM_THREADS=1 and run:

    python -m unittest check_resistance check_plume check_network check_spatial
    python split_test.py
    python resistance.py > local-results.csv
    python tracer_check.py

[18 scenarios](resistance.csv) use 40 × 20 × 13 cells, 0.025 s steps. Share is the lower inlet fraction. Cs blank uses the old constant coefficients (both 1e-4 m²/s). Cs zero uses 1.5e-5 m²/s momentum and 2.1e-5 m²/s scalar diffusion. Cs .17 adds staggered symmetric stresses 2 νt S with νt = (Cs Δ)² sqrt(2 S:S), Δ the cube root of cell volume. Interior shear squares are averaged to centers, outer shear stress set to zero for this extra term. Extra scalar diffusivity νt/0.7. These exploratory coefficients are uncalibrated. No resolved turbulence claim.

Resistance is a distributed momentum sink −8 u per second in cylinders of radius 30 mm at x=180 mm and y=60 or 240 mm spanning z=20–180 mm. Scalar volume remains permeable. This screens flow diversion, not an impermeable perch. Statistics include all cells. The 20% diagnostic is arbitrary. Peak eddy viscosity in m²/s is taken over all steps.

## Numerical limits

Fixed-coefficient split worst-probe values for n=10,15,20,30 are .05933, .04479, .04033, .03528. The corresponding maximum cell residual rises from .564 to .721. The last grid is 60 × 30 × 20 with fractional inlet edges. No grid independence or extrapolated order is established. The finer grid only checks the original coefficient model.

A one-dimensional pulse check gives added upwind diffusivity |u|(dx−|u|dt)/2. At nominal slot speed .06944 m/s, dx=.015 m and dt=.025 s this is about 4.61e-4 m²/s along the stream, larger than any prescribed scalar diffusion. This is a local illustration, not a uniform correction. The independent minmod tracer uses the same projected velocities, boundary fluxes and diffusivity, with first-order time stepping. It checks concentration bounds and inventory, leaving momentum and heat advection unchanged.

With Cs=.17 in the empty box, limited advection gives worse-probe residuals .155, .343, .468 (high, split, low). High still leads on this metric, but split's global mean advantage shrinks to .194−.187=.007.

## Discriminating observation

Use a bird-free fixture. Measure actual branch flows and inlet profiles, log velocity and normalized washout at A, B and corners. Repeat in reversed order, swap probes and record response lag. Use one layout for fitting, keep the split layout blind. Compare B at 60 s for split (fixed model .040 vs eddy model .289), then compare complete curves. If uncertainty covers both, do not select a closure. Measure pressure drop before applying a resistance model to physical inserts. No device sizing from these runs.
