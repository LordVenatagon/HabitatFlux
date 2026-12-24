# Working on HabitatFlux

Start with [the research handoff](research/CONTEXT.md). The repository is self-contained. No prior chat is needed. Use English for the primary README and keep the Chinese counterpart aligned. Respond in the user's language.

## Local environment check

When asked to assess the local research environment or simulation tools, follow [the local assessment](research/LOCAL-ENVIRONMENT.md). Run it only on request. Report findings in chat without installing software or changing the checkout.

## Avian research

For habitat requirements, start with [the evidence screen](research/AVIAN-HABITAT.md). Tie each proposed indicator to species, life stage, exposure duration, measured outcome and primary source. Flag engineering proxies and gaps. Never promote a simulation input, field observation or tolerance limit to a husbandry target. Check primary methods before proposing ranges.

## Continuing the research

- For an open-ended request to continue, start at the next experiment in the handoff. If it has already been implemented, inspect the latest results and address the remaining uncertainty.
- Run `python3 research/reproduce.py` from the repository root to check R01. The original script writes beside itself. Keep new calculations outside `research/HF-R01/` so the reference outputs survive.
- Prefer a small runnable experiment with an analytical check. State units, boundary conditions, sign conventions and what would falsify the prediction. Separate assumptions, simulations and measurements. Never invent measurements to fill a gap.
- If no hardware data is available, finish the model and synthetic tests, then specify which observations are needed. Keep prototype safety and independent fault protection ahead of cost reduction. Use empty enclosures and dummy loads.
- When a result changes the next decision, update the handoff with the command, evidence and remaining question. Avoid introducing workflow machinery or heavy dependencies for a small experiment.
