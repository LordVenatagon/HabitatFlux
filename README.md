# HabitatFlux · 栖候

English · [简体中文](README.zh-CN.md)

HabitatFlux explores how to keep a small habitat ventilated while controlling temperature and humidity at a cost more people can afford. Our first application is an enclosure for birds.

## Why build HabitatFlux?

Imagine trying to cool a bird enclosure on a hot, humid day. Bringing in fresh air also brings in heat and water vapor. Better insulation slows heat transfer through the walls, but it does little about the moisture entering through the vents. A thermostat can show the target temperature while humidity continues to rise.

That leaves a practical question for anyone designing an affordable enclosure. **Where should a limited budget go when insulation, ventilation, cooling and moisture control all affect the outcome?** We want to find out which conditions a simple design can handle, where it falls short, and what protection it needs when a component fails.

Our working targets are a manufacturing cost of **CNY 100 or less** and a retail price around **CNY 199**. Both are unverified. If a design cannot meet those targets with independent fault protection, we will revisit the operating range or the cost target.

## What does a bird actually experience?

Two enclosures can have the same average temperature while one directs a jet of air at the only perch or interrupts darkness every time a fan starts. We start by asking which exposures matter for a particular species, life stage and use case.

Our [first review of parrot habitat research](research/AVIAN-HABITAT.md) connects six primary studies and one review to candidate measurements. We look at temperature swings and extremes, humidity and water loss, local airflow, radiant heat, shelter, nighttime light and spectral exposure. Air hygiene and noise need further study. Some findings may change the layout or lighting without requiring another controller.

No universal setpoints have been selected. A temperature recorded in a wild nest, an acute physiological limit and a long-term housing recommendation answer different questions.

## Where would this fit?

[Existing products](research/MARKET.md) already offer local heat, automated brooding and room climate control. Our working question is whether a household with an ordinary cage and room climate control would benefit from a sheltered microclimate at the perch. We recommend comparing those options before committing to a complete device. If existing equipment or a layout change meets the need at an acceptable cost, reuse it.

## How we plan to solve it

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

### Next experiment · HF-T02

How long does an empty enclosure stay warm after heating stops? We will start with a dry enclosure, measure the steady temperature rise and subsequent cooling curve at a known airflow, then predict a second run without refitting. This will tell us whether a simple model captures heat loss and storage well enough to compare insulation options.

## Reproduce the first calculation

From the repository root, run with Python 3.8+ and the standard library.

```sh
python3 research/reproduce.py
```

The script runs in a temporary directory and checks 27 rows across four archived CSV files. Four PASS lines confirm that the calculations reproduce.

[Research handoff](research/CONTEXT.md) · [Original assumptions and sources](research/HF-R01/README.txt) · [Codex instructions](AGENTS.md)
