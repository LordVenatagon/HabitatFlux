# HabitatFlux · 栖候

English · [简体中文](README.zh-CN.md)

HabitatFlux explores affordable ways to measure and change temperature and humidity at positions a bird can reach while preserving air exchange. Any claim about suitable conditions needs evidence for the species, life stage and exposure duration. Our first application is bird habitat.

## Why build HabitatFlux?

Imagine trying to cool a bird enclosure on a hot, humid day. Bringing in fresh air also brings in heat and water vapor. Better insulation slows heat transfer through the walls, but it does little about the moisture entering through the vents. A thermostat can show the target temperature while humidity continues to rise.

That leaves a practical question for anyone designing an affordable enclosure. **Where should a limited budget go when insulation, ventilation, cooling and moisture control all affect the outcome?** We want to find out which conditions a simple design can handle, where it falls short, and what protection it needs when a component fails.

Our working targets are a manufacturing cost of **CNY 100 or less** and a retail price around **CNY 199**. Both are unverified. If a design cannot meet those targets with independent fault protection, we will revisit the operating range or the cost target.

## What does a bird actually experience?

Two enclosures can have the same average temperature while one directs a jet of air at the only perch or interrupts darkness every time a fan starts. Even when a thermometer shows a selected reading, humidity may continue to rise. We start by asking which exposures matter for a particular species, life stage and use case.

Our [review of parrot habitat research](research/AVIAN-HABITAT.md) connects primary studies and a review to candidate measurements. We look at temperature swings and extremes, humidity and water loss, local airflow, radiant heat, shelter, nighttime light and spectral exposure. Air hygiene and noise need further study. Some findings may change the layout or lighting without requiring another controller.

No universal setpoints have been selected. A temperature recorded in a wild nest, an acute physiological limit and a long-term housing recommendation answer different questions.

The [first-principles specification](research/PHYSICAL-TARGET.md) defines the physical question, model inputs and outputs, species-profile evidence and validation gates. It treats budgerigars, lovebirds, cockatiels and other parrots as evidence-bounded profiles rather than assigning one load to every parrot. An initial one-zone numerical model now checks coupled heat, dry-air and water-vapor balances. It is an engineering prototype, not a spatially resolved or biologically validated model.

## Where would this fit?

[Existing products](research/MARKET.md) already offer local heat, automated brooding and room climate control. The physical research compares room control plus the existing cage, passive layout changes and active local conditioning under declared, matched boundaries. A routine adult bird in a climate-controlled home can serve as a reference case without implying household prevalence or a product commitment. Product demand and intervention value are separate questions.

## How we plan to solve it

After the current evidence and specification phase, the later path can instantiate a declared physical case and its validation criteria:

1. **Calculate the loads.** Calculate heat transfer through the walls and the heat and moisture carried by fresh air. Account for internal heat and moisture sources. Compare how much each design change reduces the load under the same conditions.
2. **Test predictions in an empty enclosure.** Use controlled heat and moisture sources, measure airflow, and record how temperature and humidity change over time. Fit model parameters on one run and test predictions on another.
3. **Build and test the simplest viable system.** Use the measured loads to size heating, cooling, humidification and dehumidification. Coordinate fresh air and recirculation through sensor feedback. Test fault detection and independent protection separately from normal control.

We plan to keep reusable models and controls in **HabitatFlux Core**. **Avian** will define the constraints and tests specific to bird enclosures, including the fresh-air requirement. That requirement is still open.

## Where the project stands

**We have a reproducible steady-state model. We have yet to calibrate it against measurements or validate a prototype.**

The first calculation illustrates why we study temperature and moisture together. With outdoor air at 35 °C, the same enclosure went from needing added moisture to needing substantial water removal as outdoor humidity rose.

| Outdoor relative humidity | Net cooling load | Water balance |
| --- | ---: | ---: |
| 30% | 17.21 W | Add 2.44 g/h |
| 70% | 49.97 W | Remove 45.84 g/h |

In the humid case, moisture alone accounted for **31.08 W** of the 49.97 W load. This makes moisture management a priority for investigation. Equipment power consumption and cost remain unknown.

[HF-R01](research/HF-R01/loads.csv) assumes 26 °C and 55% relative humidity indoors, 3 m³/h of fresh air and an enclosure thermal conductance of 0.8 W/K. These are engineering examples only. The planned outdoor study range is −20 to 60 °C. R01 sampled selected conditions from 10 to 40 °C. Neither range establishes safe conditions for birds or a rated operating range.

### Initial numerical model

[Research priorities](research/CONTEXT.md#research-priorities) now put measured air exchange and perch conditions alongside heat loss. Compare the existing cage with passive shelter first. Test powered conditioning only if a measurable gap remains. The 36 L calculation example sets no housing dimensions.

The initial numerical model and its checks are in [research/model](research/model/README.md). Empty-fixture measurement and physical validation have not been performed.

## Reproduce the first calculation

From the repository root, run with Python 3.8+ and the standard library.

```sh
python3 research/reproduce.py
```

The script runs in a temporary directory and checks 27 rows across four archived CSV files. Four PASS lines confirm that the calculations reproduce.

[Research handoff](research/CONTEXT.md) · [Original assumptions and sources](research/HF-R01/README.txt) · [Codex instructions](AGENTS.md)
