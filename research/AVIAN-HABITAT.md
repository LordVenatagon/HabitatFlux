# Avian habitat evidence · first literature screen

**Question:** Which exposures should HabitatFlux measure, and what outcomes would tell us they matter to a bird? This is a targeted screen of six primary studies and one review. It establishes candidate variables, with no validated husbandry setpoints. The initial engineering use case is a ventilated enclosure. Species, life stage, occupancy and duration of use remain open.

## What the studies actually support

Each entry separates the study from the proposed engineering response. Links point to original articles or indexed abstracts. Evidence reviewed here includes full methods for [1, 3] and abstract-level findings for [2, 4–6].

### 1. Thermal history in an occupied nest

[Larson et al., 2015, Emu](https://doi.org/10.1071/MU14081) · [full paper](https://researchmgt.monash.edu/ws/portalfiles/portal/290248690/54030479.pdf)

The researchers recorded nest-box temperatures in crimson rosellas (*Platycercus elegans*) and related means, variability and low and high extremes to growth and breeding outcomes. Milder minima were associated with heavier nestlings. The trend toward poorer fledging success under greater variability was uncertain. No clear effect emerged for clutch size or hatching success.

**Implication:** Keep time series, minima, maxima and variation. Analyze cold and hot excursions separately. These observational nestling results cannot establish an adult pet's preferred temperature or prove that constant temperature is optimal.

### 2. Humidity and water loss

[Can birds do it too? · 2017](https://pmc.ncbi.nlm.nih.gov/articles/PMC5719167/)

Budgerigars (*Melopsittacus undulatus*) maintained approximately constant insensible evaporative water loss over a range of relative humidities at three air temperatures. A simple proportional response to environmental drying power would miss this regulation.

**Implication:** Record temperature and relative humidity together. Derive vapor pressure and humidity ratio for the enclosure balance. Keep bird water loss as a separate uncertain model input. A humidity sensor cannot measure dehydration. R01's 1 g/h is a dummy source.

### 3. Wind, radiation and shelter

[Kearney et al., 2016, night parrot water budget · methods and Fig. 1](https://www.nespthreatenedspecies.edu.au/media/wfndkstt/project-4-1_2016_kearney_et_al-an-estimate-of-the-water-budget-pdf.pdf)

Field observations and a biophysical model linked microclimate to the estimated water budget of the Australian night parrot (*Pezoporus occidentalis*). The model compared exposed and shaded locations. The low wind speed inside shelter was an assumption. The study did not measure a preferred indoor draft speed.

**Implication:** Compare a sheltered position with a position exposed to airflow or radiant heat. Record local air speed and radiant conditions separately from total fresh-air delivery. Do not transplant wild roost conditions into a cage specification.

### 4. Heat stress and the limits of fixed loads

[Avian thermoregulation in the heat · 2018](https://pubmed.ncbi.nlm.nih.gov/29440360/)

Under acute extreme heat, mulga parrots and galahs showed large increases in evaporative water loss and metabolic rate, alongside rising body temperature. The protocol investigated physiological limits.

**Implication:** Test sensitivity to changing sensible and vapor sources in the model. Compare this with [2], which concerns insensible losses under different conditions. Neither experiment supplies a universal stress threshold, a continuous rating or a reason to expose birds to heat.

### 5. Nighttime light disturbance

[Captive budgerigar light experiment · PMID 31809592](https://pubmed.ncbi.nlm.nih.gov/31809592/)

A study of 36 budgerigars compared groups over four months. An hour of bright light in the middle of each night affected stress responses and reproduction. Light timing, duration and spectrum were part of the exposure.

**Implication:** Log dark-period interruptions from displays, indicators and room lighting. This treatment cannot establish a safe low-light threshold or a universal day length.

### 6. Spectral exposure and diet

[Stanford, 2006, Veterinary Record](https://doi.org/10.1136/vr.159.8.236)

In two groups of 20 grey parrots on different diets, plasma ionized calcium increased with UVB exposure. The vitamin D metabolite response differed by diet. A separate Pionus cohort under natural sunlight did not show the same significant increases.

**Implication:** Document spectrum, exposure geometry, barriers and diet when interpreting evidence. Visible illuminance cannot quantify UVB. This finding does not justify adding a UV source or prescribing a dose.

### 7. Air hygiene · indirect evidence

[Aspergillosis in Wild Birds · review](https://pmc.ncbi.nlm.nih.gov/articles/PMC8004873/)

The review discusses airborne fungal sampling and shared environmental exposure in captive birds across species. It does not yield a parrot-specific airborne limit. Document persistent wet surfaces, substrate condition and cleaning. CO₂ and particle counters cannot identify viable fungi.

## What to measure in an empty enclosure

The following is an engineering proposal derived from the evidence above. It is not a shopping list or a requirement to actively control every variable.

| Question | Measurement and units | Where and how to interpret it |
| --- | --- | --- |
| Does the average conceal extremes? [1, 4] | Air temperature (°C), min/max, standard deviation, rate (°C/min), excursion duration (min) | Synchronize room, inlet and at least two representative perch positions. Report sample interval and window. Label any test boundary as synthetic. |
| Where does moisture go? [2, 4, 7] | RH (%), pressure (Pa), humidity ratio (g/kg dry air), dew point and coldest surface temperature (°C) | Pair T and RH at each location. Track surface minus dew point and visible wetness. Condensation risk is a physical indicator, not a disease diagnosis. |
| Can a bird move out of a jet or radiant load? [3] | Local speed (m/s), direction, surface or globe temperature (°C), shade and geometry | Compare exposed and sheltered positions at the same time. Document sensor response and uncertainty. Spatial choice requires a physically accessible alternative. |
| Does air actually get replaced? [3, 7; engineering extension] | Outdoor air flow (m³/h), volume (m³), nominal air changes per hour, optional indoor–outdoor CO₂ difference (ppm) | Separate recirculation from fresh air. An empty box without a known source cannot validate occupied CO₂ levels. No minimum flow is established. |
| Is there a light disturbance? [5, 6] | Visible illuminance (lux), timing, uninterrupted darkness (h), interruptions and duration, spectral irradiance if relevant | At head height facing the source and in shelter. Record light leaks during fan, alarm and display cycles. |
| What does this screen leave unresolved? | PM2.5/PM10 (µg/m³), ammonia (ppm), airborne fungi, fan noise spectrum and peaks, vibration | Candidate research questions only. Seek direct species and exposure evidence before choosing limits, sensors or interventions. |

## Additional evidence · household housing trade-offs

[Evaluation of welfare indicators for companion parrots: a Delphi consultation survey](https://www.sciencedirect.com/science/article/pii/S0168159125000243) reports that among 20 respondents rating welfare impact, 19 rated cage characteristics highly, 19 rated time outside the cage highly, 18 rated access to a retreat highly and 17 rated air quality highly. These are expert judgments, not measured effect sizes or consumer demand. Compare accessible space and freedom to move alongside thermal performance. Do not require prolonged confinement to make cooling effective. See the [household alternatives](MARKET.md).

## Next research decision

1. Choose one species, life stage and context. A non-breeding adult budgerigar in routine indoor housing is a candidate because [2, 5] offer direct evidence. Keep nestlings, breeding boxes, transport and clinical care separate.
2. Search for long-duration housing and preference studies with access to alternative microclimates. Extract sample size, acclimation, diet, exposure duration, measurement position, controls, outcomes, effect size and uncertainty. Use full methods before proposing any limit. Record disagreements and missing evidence.
3. Pair every proposed range with its population, endpoint, duration and source. Keep field observations, preference, physiological compensation, acute tolerance and safe long-term housing distinct. Do not borrow human indoor-air limits or poultry production targets as parrot requirements.
4. Continue dry empty-box physics in parallel. A useful first comparison is two fan arrangements at matched measured fresh-air flow. Compare local speed and temperature across perch positions. A matched mean with different local exposures would show why a single sensor is insufficient.

No live-animal exposure tests are proposed. Species-specific husbandry and protection limits remain open for avian veterinary review.
