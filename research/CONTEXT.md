# Research handoff · Coupled rectangular baseline

[Unified calculation and evidence boundaries](model/COUPLED.md). Use Region for prescribed renewal and effective mixing. Numerical verification supports comparative physical-principle studies under those assumptions. Empirical joint error remains unknown. No apparatus drawings or product commitments.

## Domain record

[Domain and reduction rules](model/DOMAIN.md) govern further comparisons. Use cubes and rectangular volumes as the primary geometry. Retain the tall cavity as a diagnostic. Escalate local wall detail only when its uncertainty changes transport, phase or decision outputs.

## Earlier cross-temperature results

[Transfer test](model/TRANSFER.md) used the second temperature difference for velocity only. Frozen coefficients improved the middle traverse. Upper cold-wall downflow remains too weak and displaced inward at the original temperature difference. No global default change. The second traverse has now been used.

[First calibration](model/IDENTIFY.md) improves temperature and velocity MAE at two held-out heights, but worsens the upper peak. Retain the candidate only for comparison. Heights .30 and .70 have now been evaluated. The same experiment cannot establish transfer to another flow regime.

[Theory baseline](THEORY.md) closes the initial mathematical scope. The next phase is parameter identification and independent validation. Earlier next-step notes below are historical hypotheses. Do not start geometry or device design from this handoff. Only reopen a specific assumption if it blocks a decision or fails a controlled comparison.

## Research record

## Finite vapor relaxation

[Rate sensitivity and stability](model/RELAXATION.md). The two specified warm saturated modes retain their growth or decay signs for every positive relaxation time. Transient temperatures and velocities still depend on that time. No relaxation times were measured. Ice is included only in the parcel calculation.

## Conserved warm phase dynamics

[Phase transition and spectral checks](model/PHASE.md). Total water and enthalpy remain continuous through equilibrium condensation and evaporation. Temperature sensitivity has distinct one-sided limits. The six forced integrations and local spectral tests are independent of the unresolved external velocity benchmark.

## Finite modes and phase limits

[Analytical onset, nonlinear integrations and saturated tangent](model/FINITE.md). Free-slip finite layers admit both types of instability. Retained liquid changes the density derivative. The next unresolved question is continuity of conserved enthalpy and total water across saturation.

## Dimensionless verification and moist stability

[Derivation and numerical checks](model/SIMILARITY.md). Equal thermal and vapor diffusivity can suppress growing modes despite a positive total restoring gradient. Independent vapor diffusivity is optional. Keep the analytical mode limits separate from measured performance. Next check finite-domain growth and saturation sensitivity.

## Held-out cavity traverses

[Wall study](model/WALL.md). Mid-height velocity improvement fails to preserve the upper peak. Keep production assumptions unchanged and test end-region circulation on another thermal condition. Reproduction commands and all scores are in the study.

## External natural convection comparison

[Measured cavity profiles](model/CAVITY.md). Run python3 research/model/cavity.py | python3 research/model/score_cavity.py. All six runs overpredict peak speed. Hold quantitative layout decisions. Check end walls and momentum transport independently before transferring to ventilation.

## Sensitivity of the layout decision

[Resistance and transport comparison](model/RESISTANCE.md). Run python3 research/model/resistance.py and python3 research/model/tracer_check.py. The split advantage at two probes reverses under lower base diffusion. Whole-volume and probe rankings differ. Prioritize held-out washout measurements over a design choice.

## Transient 3-D screening

[Momentum, buoyancy and wet-wall test](model/PLUME.md). Run python3 research/model/compare_plume.py and python3 research/model/split_test.py. Split supply lowered the worse of two 60 s tracer residuals but missed a high-residual region. Check corners and actual branch flows in a held-out empty fixture. Synthetic screening only.

## Spatial screening

[Matched-flow comparison](model/SPATIAL.md). Run python3 research/model/check_spatial.py. Lowering the inlet shifted local mean age in opposite directions at two probes across 27 synthetic cases. Test tracer decay at both positions before choosing geometry. Linear resistance omits jet momentum.

## Two-zone experiment (synthetic)

Run python3 research/model/check_network.py. [Network assumptions and results](model/NETWORK.md). Increasing effective interzone opening from 10 to 40 cm² reduced simulated temperature contrast from 1.06 to 0.795 K. Next measure room and interzone exchange separately with empty fixtures and test a held-out opening. No validated local fields.

## Where work stands

HF-T01 established conservation assumptions. The first time-dependent numerical model is now in research/model. R01 remains the reference steady-state calculation set. No enclosure transient measurements are available.

The longer path is moisture and airflow (T03–04), functional design, architecture, optimization and manufacturing (T05–08), then prototype and validation (T09–10). Heating, cooling, humidification, dehumidification, fresh air and recirculation interact. Sensing, feedback, fault detection and independent protection remain design goals. The working manufacturing cost target is ≤ CNY 100 at roughly CNY 199 retail. Neither figure is a verified estimate.

## Avian evidence and engineering inputs

Read [the habitat evidence screen](AVIAN-HABITAT.md) before selecting biological requirements. Identify species, life stage and use context. Keep R01 parameters labeled as hypothetical. The evidence screen provides candidate biological endpoints. The initial numerical model is implemented; spatial airflow remains unresolved.

If a later phase opens empty-box work, compare two inlet layouts at matched measured fresh-air flow, heat input and ambient conditions. Record simultaneous local air speed and temperature at exposed and sheltered positions. Compare local differences with the box mean and instrument uncertainty. Keep this spatial check separate from calibration of a lumped model.

## Physical model

The sole active research goal is a predictive physical model for coupled heat, water vapor and airflow around a bird and its enclosure. The model must conserve mass and energy, expose bird-source terms with evidence and uncertainty, and predict time-dependent local physical states. Keep biological preference and product demand out of the model objective.

The initial numerical model is in research/model. It couples a fixed-pressure, fixed-volume, well-mixed zone energy balance to dry-air inventory and water-vapor balance, with bird dry-heat and EWL as separate inputs. Analytical balance checks and an RK4 time-step convergence check pass. Its reference run uses direct budgerigar EWL data at the study condition and labels enclosure inputs as hypothetical. An optional lumped body is now coupled to this zone.

## What R01 contains

The six files in [HF-R01](HF-R01/) are the extracted contents of hf_round01 in HabitatFlux_HF_R01.zip. Original ZIP SHA-256 is `594eee9d08bfc79917766f2fe63dce10b1e3c3f16af69b86ef2bce5789dadf91`. [Source notes](HF-R01/README.txt) cite ASHRAE and Ferrotec. The [script](HF-R01/hf_l0.py) uses a Magnus approximation for saturation pressure.

- [Loads](HF-R01/loads.csv) assumes 101325 Pa, 26 °C, 55% RH, UA 0.8 W/K, outdoor air 3 m³/h, 3 W sensible heat and 1 g/h vapor injected at the indoor temperature. RH inputs are fractions. Positive net extraction means cooling. Positive water removal means dehumidification. The 36 L reference volume enters the illustrative storage calculation only.
- [Sensitivity](HF-R01/sensitivity.csv) varies UA and fresh air at 35 °C and 70% RH. Halving UA from 0.8 to 0.4 W/K saves 3.6 W at 3 m³/h. Ventilation requirements remain unresolved. A lower load alone cannot justify reducing fresh air.
- [Thermoelectric screen](HF-R01/tec.csv) finds no solution for the 49.97 W case at a 12 °C surface under the three modeled hot-side resistances. This is a generic module model with a limited current search. No specific part has been tested.
- [Recovery](HF-R01/recovery.csv) assumes balanced flow and hypothetical effectiveness. Leakage, fan power and practical condensate handling remain open.

The −20 to 60 °C outdoor range is a research envelope. Before extending R01 below freezing, define the humidity reference over ice or liquid water and account for frost. The outdoor humidity matrix is still open.

## Knowledge base and current model

The next phase can begin from established conservation laws and bounded empirical source data. Do not treat missing inputs as zero or transfer a value between species without evidence.

- **Established theory:** dry-air mass, water-vapor mass and energy balances; humidity ratio as vapor mass per dry-air mass; inter-zone exchange cancels in a closed aggregate balance; RH derives from temperature, pressure and vapor amount; energy and vapor carried across interfaces must use one enthalpy reference and phase-change energy is counted once.
- **Direct but bounded parrot measurements:** budgerigar, red-rumped parakeet, eastern rosella and red-capped parrot studies report whole-animal EWL under specified temperature/RH and resting/night protocols. Budgerigar studies also report gas exchange, ventilation and body temperature. Keep each response attached to species, sample, hydration, activity, temperature, RH and duration.
- **Derived rather than measured:** gas-exchange metabolic heat, thermal conductance, some TEWL estimates, and lovebird flight heat partitions are calculations with stated assumptions. None directly supplies routine bird-to-enclosure net sensible heat.
- **Unknown for the physical model:** net bird sensible heat flux under target states, complete paired heat/EWL response surfaces, individual and group covariance, species transfer outside tested ranges, actual cage exchange and velocity fields, and enclosure heat capacity/conductance/sorption. Keep as unknowns or bounded sensitivity inputs.

Run python research/model/check_bird.py alongside validate_model.py and run_reference_case.py. Fixed conductance fitted at 25 C overpredicts body temperature by 2.98 K at 30 C even with condition-specific oxygen and EWL. Next test independent evidence for variable conductance before extrapolating. Direct dry flux and body capacity remain unverified.

## Later extension · spatial enclosure and empty-fixture validation

The lumped transient equations below remain a limiting-case reference. Spatial flow and lumped walls have since been modeled. Empty-fixture measurements remain unavailable.

Implement a small Python model with constant outdoor temperature and measured or explicitly assumed inputs. Isolate sensible heat first. Disable vapor injection and moisture conditioning for this comparison.

    H = UA + m_dot * cp                [W/K]
    C_eff * dT/dt = Q + H * (T_out - T)
    T_inf = T_out + Q / H
    tau = C_eff / H
    T(t) = T_inf + (T_initial - T_inf) * exp(-t / tau)

Use seconds, watts, kg/s and J/K. Use mass flow and specific heat on the same mass basis. Include all internal dissipation in Q. Model power loss as a new segment with continuous temperature and updated Q and airflow if fans stop.

Check zero flow, zero heat, steady state and the 1/e decay after one time constant for H > 0. For H = 0 use the linear energy balance. Compare with the sensible terms of R01 only. Air heat capacity alone omits walls and fixtures.

For calibration, log timestamps, indoor and outdoor temperatures, actual heater power, ventilation flow and fan state. Record box dimensions and materials. Estimate H from a steady heating plateau and C_eff from decay with unchanged airflow. One run identifies combined H only. Measure flow or repeat at different known flows to separate ventilation and wall losses. Predict a held-out run without refitting and report residuals and peak absolute error. If errors track fan state or show multiple decay rates, investigate those effects before adding model complexity.
