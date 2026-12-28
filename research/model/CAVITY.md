# External test of buoyancy-driven flow

**Decision:** reject quantitative velocity use for this case. A smaller temperature error did not imply a better velocity field. No correction factor transferred to the habitat.

## Data

Betts & Bokhari (2000), [primary paper](https://doi.org/10.1016/S0142-727X(00)00033-3), lower temperature difference case. [Wall conditions](https://pmc.ncbi.nlm.nih.gov/articles/PMC7127015/). Numeric experimental traverses transcribed from OpenFOAM-plus [temperature](https://develop.openfoam.com/Development/OpenFOAM-plus/-/blob/69f5fbfe34d5ac8e76e4809cb591433d6bba1be8/tutorials/heatTransfer/buoyantSimpleFoam/buoyantCavity/validation/exptData/mt_z0_50_lo.dat) and [vertical velocity](https://develop.openfoam.com/Development/OpenFOAM-plus/-/blob/a3706be52d1e049ec3de81ca7e7764e5570dbef9/tutorials/heatTransfer/buoyantSimpleFoam/buoyantCavity/validation/exptData/mv_z0_50_lo.dat). 51 temperature and 28 signed velocity samples at half height and center depth. No CFD reference output used. Some temperature values were visible during source discovery. The first four cases were specified before extracting the full traverses. The last two are follow-up diagnostics using existing coefficients. No fit, no claim of a formally blind trial.

## Reproduce

From research/model run python cavity.py > predictions.jsonl then python score_cavity.py < predictions.jsonl. Tests: python -m unittest check_cavity check_resistance check_plume check_spatial check_network.

The dry adapter reuses Box.momentum, pressure projection and flux. It replaces the ventilated geometry and coupled wall model with a closed 0.076 × 2.18 × 0.52 m box. Cold left wall 15.1 °C, right 34.7 °C. Other surfaces assumed insulated, including the actual apparatus's conducting end walls. Uniform initial air 24.9 °C at rest. No humidity, source or radiation. Coarse depth resolution and wall modeling limit inference. The 298.15 K buoyancy reference is unchanged. No resolved turbulence claim.

Average 40–60 s. Compare by linear interpolation from cell centers with fixed wall temperatures and zero wall speed. Equal point weights emphasize densely sampled near-wall regions. Maximum change from the prior 20 s average is a drift diagnostic only. Experimental time statistics are not reproduced. Distinct grids also change time step (0.02 then 0.01 s).

| Grid | Transport | T MAE K | T max error K | Vertical MAE m/s | Peak absolute speed at sample points m/s |
|---|---|---:|---:|---:|---:|
|12×81×3|fixed|2.069|3.919|.0795|.253|
|12×81×3|low|1.023|2.492|.0878|.299|
|20×121×3|fixed|2.094|3.942|.0809|.248|
|20×121×3|low|1.063|2.518|.0907|.319|
|20×121×7|low + eddy|.504|1.431|.1102|.275|
|20×121×7|low|1.062|2.516|.0902|.318|

Fixed uses 1e-4 m²/s for both coefficients. Low uses 1.5e-5 for momentum and 2.1e-5 for heat. Eddy adds the existing Cs=.17 stress and scalar closure from resistance.py. At seven depth cells the largest successive temperature/velocity window changes were .0021 K/.00015 m/s with eddy and .098 K/.0051 m/s without. Measured peak absolute vertical speed was .140 m/s. All configurations overshoot. No quantitative ventilation, tracer, condensation or animal validation follows.

Next isolate end-wall thermal conditions and near-wall momentum transport with grid and time refinement. Reserve a separate experimental traverse for evaluation after any calibration. A forced ventilation experiment remains necessary before selecting a slot geometry.
