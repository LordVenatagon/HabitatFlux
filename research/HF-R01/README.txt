HabitatFlux HF-T01/T02 Round 01 — uncalibrated L0 calculations
Run: python hf_l0.py (Python 3, no external packages).
Inputs are hypothetical engineering test conditions, not bird care guidance.
36 L reference space, UA 0.8 W/K, fresh-air volume at outdoor conditions 3 m3/h,
26 C/55% target, 3 W sensible dummy load, 1 g/h externally injected water vapor
at target temperature, 101325 Pa. No solar, door opening, equipment heat, thermal
bridges beyond UA, or safety margin. Signed net extraction assumes liquid water
addition/removal at target temperature. Actual humidification, dehumidification,
reheat and auxiliary energy may differ; this is not a component sizing result.
TEC: generic 127-couple 6 A scaled equivalent, not a verified SKU; constant
external thermal resistances, no airflow or condensation rate solution.
Recovery: assumed sensible/latent effectiveness, not product data; balanced
flows, no leakage or parasitic energy. Radiant example is not a bird comfort model.
Sources: https://handbook.ashrae.org/handbooks/F25/SI/F25_Ch01/F25_Ch01_si.aspx
https://thermal.ferrotec.com/technology/thermoelectric-reference-guide/thermalref11/
Model outputs: loads.csv, sensitivity.csv, tec.csv, recovery.csv.
