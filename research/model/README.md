# Initial numerical model

zone_model.py is a one-zone, well-mixed, constant-pressure model with a fixed
geometric volume. It couples dry-air inventory, water vapor and moist-air
energy. Ventilation is specified as dry-air inflow. Exhaust is derived from
the ideal-gas inventory so the pressure and volume constraint is respected.
The enclosure is represented by one effective heat capacity and one UA path.

For zone temperature T in deg C and humidity ratio w in kg water/kg dry air:

```text
M_da = (P V / (R_da T_K)) / (1 + w / epsilon)
d(M_da w)/dt = m_in w_in - m_out w + G_v
dM_da/dt = m_in - m_out
U = C_s T + M_da [cv_da T + w (h_fg,0 + cv_v T)]
dU/dt = m_in h_in - m_out h + UA(T_boundary - T)
        + Q_bird,dry + Q_other + G_v h_v(T_source)
```

With temperature in deg C and the stated reference, dry-air internal energy
is cv_da*T - R_da*273.15, vapor internal energy is h_fg,0 + cv_v*T -
R_v*273.15, dry-air enthalpy is cp_da*T, and vapor enthalpy is
h_fg,0 + cp_v*T. This keeps h-u = R*T_K. The dry-air inventory derivatives
follow from fixed pressure and volume. Outlet flow is m_in - dM_da/dt.
Runge-Kutta 4 advances temperature and humidity ratio while satisfying these
balances.

Q_bird,dry is heat transferred across the bird boundary excluding the
enthalpy carried by water vapor. G_v is whole-animal vapor mass flow. They
are separate inputs. Metabolic rate is not substituted for Q_bird,dry. The
current one-zone version treats solid heat capacity as a lumped value at zone
temperature. It has no condensation, sorption, spatial airflow, separate wall
temperature, radiation network or explicit bird-body state. It errors if
supersaturation occurs.

## Reference run

Run python run_reference_case.py from this directory. It uses the budgerigar
group-mean mass and EWL reported by Eto et al. (2017) at 25 deg C and nominal
40% RH. Their product, about 0.0438 g/h, is an approximate group-mean product,
not an individual value. The 36 L volume, 0.8 W/K UA and 3 m3/h flow are
hypothetical R01 engineering inputs. Bird sensible heat is left at zero only
for this moisture-source demonstration because the cited study does not
measure that flux. The run is not a household prediction or biological
validation.

## Verification checks

Run python validate_model.py. Checks cover a stationary uniform source-free
state, no spurious temperature change when vapor enters at zone temperature,
the closed-form steady vapor balance, the full energy-rate identity, positive
dry-air inventory/exhaust flow, and convergence under time-step halving.
These check the implementation and conservation structure, not biological
accuracy.

## Coupled bird experiment

Run `python research/model/check_bird.py` from the repository root.
[Source table and protocol](../PHYSICAL-TARGET.md) from Eto et al. (2017),
[Supplement](https://doi.org/10.6084/m9.figshare.5576827.v1).
At nominal 40% RH we use group means for resting males. Each condition
supplies its own mass, oxygen consumption and EWL. Assume zero exported
work, negligible storage for the steady comparison and 20 J/ml oxygen
(19 and 21 are sensitivity scenarios). These assumptions are unmeasured.

Dry transfer D = G(Tb - Ta) in W is positive into the shared air/solid node.
The lumped body obeys C dTb/dt = P - D - E [hv(Tb) - 4180 Tb].
E is evaporated kg/s. Equivalent liquid replacement at body temperature
keeps mass constant. The zone receives D and E hv(Tb), so adding both
balances leaves P and the liquid supply enthalpy as external inputs.
The coupled solver overrides vapor temperature with Tb, neglecting any
interface gradient. No independent radiation, posture or feedback control.

At 25 C fit G = 0.02129 W/K. Holding G fixed predicts 38.62 and 42.28 C
at 20 and 30 C versus 37.6 and 39.3 observed. Only Tb is withheld.
The 30 C bias exceeds 2.9 K across the oxygen scenarios. Reject transfer
of this closure for accurate absolute Tb prediction across those conditions.
This comparison cannot identify the cause or quantify individual error.

The 1 h dynamic case assumes C = 100 J/K and the reference enclosure.
It tests coupling only. Checks cover isolation, exponential cooling,
combined energy and water rates at the initial state, and step refinement.
Transient prediction needs independent capacity and time series.

## Conductance comparison

Run `python research/model/check_conductance.py` with Python 3.10+.
Hold out one nominal humidity band at a time across all three temperatures.
With measured oxygen and EWL still supplied, mean absolute body-temperature
error across 12 group means falls from 1.92 K (one fitted conductance)
to 0.58 K (one per temperature) at 20 J/ml. Removing 25 C as well and
interpolating from 20 and 30 C gives 2.70 K error at 25 C. Treat interpolation
as experimental. These are repeated groups, with no independent birds or
transient observations held out.
