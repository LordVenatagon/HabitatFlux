# Thermal and vapor buoyancy: verification and local stability

Run python similarity.py, python stratification.py and python -m unittest check_similarity from research/model. The first program produces [dimensionless results](similarity.csv). No geometric selection or performance limits are inferred.

## Separating discretization from physical modeling

Use unit side, thermal diffusion time and thermal diffusivity divided by side length as velocity scale. Pr = ν/α = 0.71 and Ra = g β ΔT L³/(να). Momentum diffusion coefficient is Pr and buoyancy coefficient Ra Pr. Side temperatures ±0.5 with insulated horizontal boundaries. A single invariant depth cell with negligible transverse friction approximates two dimensions. Reuse the pressure projection and momentum operator. Compare central versus donor-cell advection for momentum and temperature together. Central is an experimental option here only.

Reference [de Vahl Davis 1983](https://doi.org/10.1002/fld.1650030305), Table V. Sample maxima of horizontal and vertical velocity on the respective midlines and hot-wall mean heat flux against published mean Nu. Sampling location and wall versus domain averaging contribute to discrepancy. Stopping test: relative changes of these three metrics measured against reference scales under 1e-6 over three consecutive 100-step windows. This is numerical verification, not physical validation.

For 48² central at Ra=10³–10⁵, largest absolute midline component error is 0.62% or less and heat transfer error below 1.63%. At 10⁶ the corresponding errors are 1.54% and 5.12% (rounded). These data do not explain away the earlier tall-cavity mismatch. They isolate a simpler laminar regime. No assertion of convergence in turbulent flows.

## Moist air at fixed pressure

Let w be vapor mass per dry mass, ε the dry/vapor gas constant ratio and T absolute temperature. Density is proportional to (1+w)/[T(1+w/ε)]. Linear buoyancy b/g = β δT + γ δw, β=1/T and γ=(1−ε)/[(ε+w)(1+w)]. At 25 °C, RH 50%, 101325 Pa the exact constant-density offset for +1 g/kg dry is −0.17634 K. This is a state relation only. The existing plume buoyancy coefficient remains a dilute approximation.

## Linearized local modes

Assume unsaturated Boussinesq perturbations about constant vertical gradients, no mean shear or rotation, constant transport coefficients, no phase change or radiation. Upward height z. Define Nt = g β dT/dz and Nw = g γ dw/dz in s⁻², with temperature gradient interpreted relative to an adiabatic reference if required. For Fourier wavenumber k and horizontal fraction χ=k_h²/k², projection of buoyancy into vertical acceleration multiplies it by χ.

Let a=νk², b=αk², c=Dk². Eliminating thermal and vapor buoyancy from the linearized vertical motion gives

    (λ+a)(λ+b)(λ+c) + χ [Nt(λ+c) + Nw(λ+b)] = 0.

For monic coefficients 1,p,q,r all roots decay iff p,q,r>0 and pq>r. A zero root is possible at r=0 and a neutral oscillatory pair at pq=r with q>0. When b=c the polynomial factors into (λ+b)[(λ+a)(λ+b)+χ(Nt+Nw)]. Equal diffusivity therefore suppresses the two differential-diffusion mechanisms in the following examples.

Use ν=1.5e−5, α=2e−5 m²/s, k²=100 m⁻² and χ=0.5. Both synthetic examples have Nt+Nw=0.001 s⁻². As D increases from α to 2.5e−5 m²/s:

| Nt | Nw | first neutral D in interval, m²/s | growth at upper endpoint, s⁻¹ |
|---:|---:|---:|---:|
| .010 | −.009 | 2.40225e−5 oscillatory | 0.000392 |
| −.009 | .010 | 2.22370e−5 stationary | 0.002339 |

These are mode-specific counterexamples, not universal critical values. Confirmed by direct eigenvalues. A finite domain might exclude these modes. Near saturation latent heat invalidates the dry linearization.

Box now accepts optional vapor_diff in m²/s. Relative to shared diffusivity the extra face flux is (α−D) grad w with matching vapor enthalpy transported at arithmetic face temperature. This preserves uniform temperature under pure vapor diffusion. The common eddy increment is unchanged. Defaults reproduce the old model. A discrete cosine decay test checks independent diffusivity and combined inventories. The analytical mode calculation does not establish nonlinear onset in the 3D solver.
