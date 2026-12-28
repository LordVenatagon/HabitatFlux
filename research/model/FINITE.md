# Finite-layer stability and the warm saturated limit

From research/model run python finite_modes.py, python saturated.py and python -m unittest check_finite. [Ten synthetic integrations](finite_modes.csv). Parameters follow [the unsaturated calculation](SIMILARITY.md). This is analysis of idealized equations only.

## Finite modes

Horizontal period 2H, height H, fixed scalar perturbations zero and impermeable free-slip upper and lower boundaries. Constant material coefficients and imposed background gradients. With positive total restoring gradient and integer m,n ≥ 1, K = (m²+n²)π²/H² and χ = m²/(m²+n²). Uniform horizontal translation is excluded. Horizontally uniform scalars simply diffuse.

From the cubic stability conditions, instability requires K²/χ below one of

    Rs = −(Nt D + Nw α)/(ν α D)
    Ro = −[(ν+α) Nt + (ν+D) Nw]/[(ν+α)(ν+D)(α+D)].

Indeed these bound the signs of r and pq−r respectively, while p,q remain positive. The minimum of (m²+n²)³/m² is 8 at (1,1): n=1 minimizes for fixed m and (u+1)³/u increases for u=m²≥1. Thus Hcrit = [8π⁴/max(Rs,Ro)]^(1/4) for positive maximum. Otherwise no growing mode. These thresholds depend on both gradients, assumed transport coefficients and boundary conditions.

| Nt, Nw (s⁻²) | onset | Hcrit (m) | below / above examples (m) | measured modal growth in simulation (s⁻¹) |
|---|---|---:|---|---|
| −.009, .010 | stationary | .123652 | .11 / .15 | −.003713 / .003664 |
| .010, −.009 | oscillatory | .264702 | .25 / .30 | −.000211 / .000290 |

## Finite amplitude

Vorticity ω = ∂x w − ∂z u, with w vertical velocity. Advect ω and both buoyancy perturbations with the incompressible velocity obtained by spectral inversion. Sources are ∂x(bt+bw), −Nt w, −Nw w respectively. Diffuse with ν, α and D. Use an odd vertical extension, Fourier truncation strictly below one third of grid size and explicit RK4. The nonlinear runs start with the real part of the leading (1,1) eigenvector normalized to the specified velocity coefficient. Gain is the modulus of its left-eigenvector projection relative to initial value, not a point velocity.

At H=.15 m and initial coefficient 1e−4 m/s, gain after 3600 s is 7.07 instead of the unbounded linear extrapolation exp(.0036644 × 3600). At H=.30 m and 5e−4 m/s the oscillatory gain reaches 1.68 after 1800 s. No long-time attractor claim. Compare 18² and 24² padded grids and dt=.5 and .25 s. Peak RH below .52. No liquid formed in these integrations.

## Separate local two-phase linearization

At 25 °C and 101325 Pa set total water q = s(T) + .001 kg/kg dry, with s the saturation ratio. All suspended liquid travels with the gas apart from prescribed diffusion. Neglect liquid volume, settling, ice and finite-rate kinetics. Bulk density and enthalpy per dry mass are

    ρ = P (1+q) / [Rd T_absolute (1+s/ε)]
    H = h(T,s) + cl T_C (q−s).

The derivative of log density with respect to total water at fixed T changes from negative in unsaturated gas to +1/(1+q) with retained liquid. Extra water now adds mass without increasing vapor pressure. At saturation itself use one-sided limits.

Let C be the sensible heat capacity and L the enthalpy difference between vapor and liquid. With Fourier heat transport α C, vapor diffusivity D and liquid diffusivity Dl, the linear diffusion matrix for T,q has rows

    [(α C + D L s')/(C + L s'), 0]
    [(D−Dl)s', Dl].

The three-variable local operator uses these rows, projected density buoyancy and the same numerical background temperature and total water gradients as before. For Dl = 0, 1e−6 or 2.5e−5 m²/s, the previously growing oscillatory example at H=.30 becomes damped. At Dl=1e−6 the leading real part is −.002725 s⁻¹. The stationary example remains unstable, now with destabilizing bulk density stratification. These are different base states. The result does not isolate latent heat as the cause. No transition across the phase boundary is simulated.

Next compare a conserved enthalpy and total-water formulation through saturation with both one-sided limits. Avoid extrapolating either Jacobian across the switch. None of these tests resolves earlier external velocity discrepancies.
