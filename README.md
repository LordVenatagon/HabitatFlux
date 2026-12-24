# HabitatFlux · 栖候

English · [简体中文](README.zh-CN.md)

How much heating, cooling and moisture control does a small ventilated enclosure need? HabitatFlux investigates low-cost microclimate control, starting with an avian enclosure. **Core** covers reusable physics and controls. **Avian** will capture application-specific constraints.

**Research stage · uncalibrated simulation.** The first model uses a dummy heat and moisture source. Its setpoints are engineering examples only. No prototype or live-animal use has been validated.

## Why humidity matters

At the same outdoor temperature, changing humidity changes both the thermal load and the direction of water transfer. These [HF-R01 results](research/HF-R01/loads.csv) assume 26 °C and 55% RH inside, 3 m³/h of outdoor air and a total heat transfer coefficient (UA) of 0.8 W/K.

| Outdoor air | Net heat to remove | Water balance |
| --- | ---: | ---: |
| 35 °C, 30% RH | 17.21 W | Add 2.44 g/h |
| 35 °C, 70% RH | 49.97 W | Remove 45.84 g/h |

In the humid case, moisture accounts for 31.08 W of the load. Electrical input depends on the equipment and operating conditions.

## Reproduce the baseline

Run from the repository root with Python 3.8+ and the standard library.

```sh
python3 research/reproduce.py
```

Expect four PASS lines covering 27 rows. The script runs in a temporary directory and compares the results with the [original archive](research/HF-R01/). Agreement checks reproducibility only.

## Next experiment

Estimate how insulation and ventilation affect steady temperature and cooling after power loss. Fit the model on one empty-box test and check it against a separate run. The planned outdoor study range is −20 to 60 °C. R01 samples only 10 to 40 °C.

[Research handoff](research/CONTEXT.md) · [Codex instructions](AGENTS.md) · [Original assumptions and references](research/HF-R01/README.txt)
