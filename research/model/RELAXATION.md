# Finite vapor relaxation

Run python relaxation.py, python phase_lag.py, python lag_signs.py and python -m unittest check_lag from research/model. [Parcel cycles](relaxation.csv) and [spatial cycles](phase_lag.csv) are synthetic experiments. Retain [warm equilibrium](PHASE.md) as a reference.

## Closed parcel

At fixed 101325 Pa prescribe specific enthalpy E and retain total water q. Vapor v relaxes according to dv/dt = (min(q,s(T))−v)/τ. This is a bounded-inventory phenomenological closure. The evaporation tail depends on the cap. The time constant is prescribed, not measured or inferred. The gas can transiently exceed saturation. Very high computed supersaturation flags an assumption to test, not a measured state.

For fixed v, let m=q−v and a=E−Lv0 v. If a>0, T=a/(cp,d+cp,v v+cl m). Below −Lf m use T=(a+Lf m)/(cp,d+cp,v v+ci m). Between those limits T=0 and ice mass is −a/Lf. Only vapor has a kinetic delay. Liquid and ice equilibrate immediately. No supercooling, nucleation law, settling, wall frost, particle sizes or drainage.

Start at 98% RH with saturation over ice below zero. Apply a linear enthalpy decrease and equal return. [Data](relaxation.csv) cover six initial temperatures (−20, −15, 3, 25, 55, 60 °C), three half-cycle times and five assumed τ including equilibrium. Enthalpy excursions differ between cases. Compare within a forcing history. Maxima are sampled at 201 times per half. The residual checks enthalpy reconstruction, not empirical accuracy.

At 25 °C, drop 1800 J/kg dry, 60 s per half, the largest sampled temperature departures from equilibrium are 0.0096, 0.101 and 0.471 K for τ=1,10,60 s. With τ=60 s, 0.165 g/kg dry remains condensed at the instant initial energy is restored. At 3 °C and 9500 J/kg dry, τ=60 s, the maximum difference is 1.94 K, with peak saturation ratio 1.44. Different forcing precludes attributing that contrast to freezing alone.

Writing time as t divided by ramp duration R leaves only R/τ in the parcel kinetic equation for a fixed enthalpy path. LSODA and Radau agree when both time scales are quadrupled. This similarity does not hold for full flow with independent transport times.

## Warm spatial dynamics

The 2D solver advances vapor independently with donor-cell transport, D grad v diffusion and local relaxation. Total water and enthalpy share the previous conservative face fluxes. The source redistributes phases without creating water or adding latent heat twice. Warm liquid only. Same 15% spatial forcing contrast, 60 s per half as PHASE. At n=24 and dt=.05 s, the peak spatial RMS speed was .00935 m/s at equilibrium and .00958, .01143, .01455 for τ=1,10,60 s. Refining 18 to 24 at τ=60 s still shifts speed about 4%. These are numerical sensitivities. No real velocity correction follows.

## All positive time constants for two local modes

Linearize strictly inside the retained-liquid state of [the saturated calculation](FINITE.md), 1 g/kg dry liquid and liquid diffusivity 1e−6 m²/s. Use vertical velocity, T, q and v. The exchange tendency is r(s′ δT−δv), r=1/τ. Its temperature contribution is minus L/C times that tendency. At fixed enthalpy the fast decay rate tends to (1+L s′/C)/τ. The other three eigenvalues approach the equilibrium spectrum.

The generator A(r) differs from A(0) by a rank-one matrix times r, hence each coefficient of det(λI−A) is affine in r by multilinearity. lag_signs.py computes determinants at 0 and 1 with rational arithmetic on frozen binary64 inputs and an exact outer product. For the monic quartic with coefficients a,b,c,d the wave example at H=.30 has strictly positive polynomial coefficients in r for a, ab−c, (ab−c)c−a²d and d. Routh–Hurwitz proves decay for all r≥0. For the stationary example at H=.15, both coefficients of d are negative, so a positive real root exists for every r≥0. These signs apply to the specified fundamental modes only, not an entire spectrum, an interface or a time-dependent transition.
