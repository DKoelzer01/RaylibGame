# Soak CPU Probe #3681

scenario: water/soak-dry -> PASS
Exit status: 0

## 60 s Measure

after 60 s of fluid time: soil 10.600 L of the 25 L pour, rock 16.054 L

- Soil: 10.6004902 L of 25 L (42.4%)
- Rock: 16.0539216 L of 25 L (64.2%)

## Checks

The parenthetical percentages in the check names below are static label strings
from the scenario source (tests/scenarios/water_soak_dry.cpp, "final measure at
60 s" step), historical values from when the scenario was written - they are
NOT this run's measurements. This run's measured values are the 42.4% / 64.2%
above; all three checks pass with them.

- soil holds at most 65% of its pour (measured 45%) - pass: true
- rock holds at least 50% of its pour (measured 71%) - pass: true
- soil holds less than 80% of rock (measured 64%) - pass: true

## Fluid Path

Fluid: CPU (no compute)

## Stamp

- host: b383f04a8c1b
- commit: (not recorded by the probe; the original "linux" line was the platform string, not a git commit)
