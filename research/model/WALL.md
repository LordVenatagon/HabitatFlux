# Cavity momentum sensitivity and held-out heights

Use a scratch working directory with research/model on PYTHONPATH. Run python -m wall_study then python -m score_wall. Nine profiles.npz-style outputs are named by case and overwritten on rerun. Run python -m unittest check_wall check_cavity check_resistance check_plume check_network check_spatial. See [baseline](CAVITY.md) for apparatus and assumptions.

## Evidence and scope

Same Betts & Bokhari experiment, lower temperature difference. The two additional heights are spatial holdouts in one experiment, not independent facilities. Their numeric values were transcribed into traverses.csv separately and scored after the simulation choices. Central height had already been inspected. Temperature in °C, signed vertical velocity in m/s, x in mm from cold plate. Public experimental data mirrors:

- [mt_z0_40_lo.dat](https://develop.openfoam.com/Development/OpenFOAM-plus/-/blob/5a127183c8fe53192afe94e9f671a3356a02468e/tutorials/heatTransfer/buoyantSimpleFoam/buoyantCavity/validation/exptData/mt_z0_40_lo.dat)
- [mt_z0_90_lo.dat](https://develop.openfoam.com/Development/OpenFOAM-plus/-/blob/a3706be52d1e049ec3de81ca7e7764e5570dbef9/tutorials/heatTransfer/buoyantSimpleFoam/buoyantCavity/validation/exptData/mt_z0_90_lo.dat)
- [mv_z0_40_lo.dat](https://develop.openfoam.com/Development/OpenFOAM-plus/-/blob/691dfd2c4de6193000d4fb89b3233fb8281f797a/tutorials/heatTransfer/buoyantSimpleFoam/buoyantCavity/validation/exptData/mv_z0_40_lo.dat)
- [mv_z0_90_lo.dat](https://develop.openfoam.com/Development/OpenFOAM-plus/-/blob/a3706be52d1e049ec3de81ca7e7764e5570dbef9/tutorials/heatTransfer/buoyantSimpleFoam/buoyantCavity/validation/exptData/mv_z0_90_lo.dat)

51 temperature readings per height and 28/34 velocity readings at 40%/90%. Interpolate the 40–60 s mean linearly in height and across the gap, with prescribed wall temperatures and no slip. Compare absolute peaks only at instrument positions. Velocity MAE uses signed pointwise values. [Full results](wall_scores.txt) columns: case, y/H, temperature MAE K, velocity MAE m/s, predicted absolute peak, measured absolute peak, maximum velocity change from the preceding 20 s average (last three m/s).

## Controlled changes

Reference 20 × 121 × 3, dt 0.01 s, ν 1.5e-5 and thermal diffusivity 2.1e-5 m²/s. Mid-height peak measured 0.140 m/s.

- base 0.31853. end 0.32072 imposes linear end temperatures instead of insulation. Neither represents the exact rubber end walls.
- step 0.31851 halves dt. Relative to step, gap 0.31581 uses 32 cross-gap cells and height 0.31868 uses 181 vertical cells. This tests local sensitivity only.
- stress 0.13057 uses effective momentum diffusivity 1e-4 with thermal diffusivity unchanged. stress_fine 0.13068 uses 32 cross-gap cells and half step. This is a diagnostic parameter, not a measured material property.
- wall 0.22814 adds shear-dependent transport only across the gap: νt = min(0.41 d, 0.004 m)² |∂v/∂x|, d distance to the nearest active wall. Extra thermal diffusivity νt/0.85. combined 0.11999 adds this to stress. These are exploratory assumptions, not calibrated wall laws. The last two jobs combined and stress_fine followed the central profile inspection.

## Why no default change

| y/H | measured peak | base | stress | wall |
|---|---:|---:|---:|---:|
| .40 | .146 | .318 | .132 | .228 |
| .90 | .180 | .222 | .093 | .164 |

Stress reduces velocity MAE at both heights but nearly halves the upper peak and worsens temperature MAE at both. Wall improves both MAEs relative to base at both heights, yet still overpredicts the 40% peak by 56%. No tested model reproduces the measured rise in peak magnitude toward the top at both heights. Peak accuracy and profile accuracy are separate criteria. Do not switch coefficients by location using these results.

Next test measured end temperatures and turning flow near the top, particularly the coarse depth direction and near-wall shear. Use an untouched Rayleigh number for the next external check. Avoid transferring any correction factor to forced ventilation.
