# Warm equilibrium through saturation

Run python phase_flow.py for [six runs](phase_cycles.csv), python phase_spectrum.py for the local comparison and python -m unittest check_phase_flow. SI except °C. This is a mathematical verification problem with no physical calibration.

## Conserved formulation

At fixed pressure, q = v + l is total water per dry mass. Vapor v = min(q,s(T)), liquid l = q−v. Enthalpy E = h(T,v) + cl T l. First try the dry inverse. On the wet branch the derivative at fixed q is C + L s′, where C = cp,d + cp,v v + cl l and L = hv−cl T. Both terms are positive in the warm range so the inverse is unique. The temperature and density are continuous at saturation, but dT/dE changes from 1/C to 1/(C+L s′). At 25 °C the effective capacity changes from about 1043 to 4055 J/(kg dry K). Newton inversion is checked by energy residual and against the independent bisection in habitat.py.

The fluxes below exclude advection. All face quantities use one shared value for both adjacent cells.

    Jv = −D grad v
    Jl = −Dl grad l
    Jq = Jv + Jl
    JE = −α C grad T + hv Jv + cl T Jl

No additional latent source. Use density P(1+q)/[Rd (T+273.15)(1+v/ε)] for buoyancy only. A fixed dry reference inventory, incompressible Boussinesq momentum, retained liquid with negligible volume, instantaneous equilibrium and constant coefficients are assumed. Neither fallout nor delayed nucleation, ice, radiation or variable pressure is resolved. The 0–60 °C numerical guard is not a claim of validity over that interval. This independent two-dimensional solver leaves the older 3D solver unchanged.

## Cooling and warming

Horizontal period 0.4 m, layer height 0.2 m, free slip and zero normal heat and water flux by reflection. Start at rest, 25 °C, 98% RH, 101325 Pa. Apply −30(1+A cos(2πx/0.4)) W/kg dry for 60 s then its opposite for 60 s. A = 0 or .15. With ν = 1.5e−5, α = 2e−5, D = 2.5e−5 and Dl = 1e−6 m²/s. Staggered face velocity, donor-cell advection, pressure projection by discrete Fourier inversion and two-stage SSP RK. n counts physical vertical cells. The reported error is the maximum deviation of domain means from the integrated balance.

For uniform forcing, solving s(Td)=q and dividing the sensible enthalpy drop by 30 gives Td=24.66158 °C at 11.75996 s. At 60 s the dry continuation would give 23.27337 °C. Equilibrium gives 24.29704 °C and 0.43654 g liquid/kg dry. This is suspended condensate, not removed water. Liquid returns to zero on reheating.

With A=.15, peak spatial RMS speed changed from .00858 to .00906 to .00935 m/s for n=12,18,24. Halving dt at n=18 changed it by less than 1e−7 m/s. Grid sensitivity remains and mean energy balance does not validate the velocity. Uniform forcing and zero-gravity controls yield negligible flow. All six runs close their mean budgets to 1e−8 J/kg dry and 3e−15 kg/kg dry. These residuals are arithmetic checks only.

## Local spectral test

Differentiate the same face flux and mixture buoyancy with respect to E,q, separately in the two smooth regions. For each local background transform the imposed T,q slopes to E,q using the state Jacobian. The pressure projection and wavenumber are the same as in [the previous analysis](FINITE.md). Compare the resulting three eigenvalues against the previous analytical matrices at two differentiation steps. The largest discrepancy was below 2.2e−9 s⁻¹. For the oscillatory example, the leading real part changes from +0.000290 to −0.002725 s⁻¹ between base states. The stationary example remains unstable. At the transition itself there is no single Jacobian. The cooling cycle is forced and does not test spontaneous growth there. No conclusion about actual turbulent velocity accuracy follows.
