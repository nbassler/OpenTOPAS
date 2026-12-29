# ProtonLETMethodC: a proton LET scorer for OpenTOPAS

Draft, not released. Known limitations: [TODO.md](TODO.md).

Dose-averaged and fluence-averaged proton LET with method C of Cortés-Giraldo and Carabe (2015), https://doi.org/10.1088/0031-9155/60/7/2645, plus a correction for the long last step of stopping protons. Compared with the built-in `ProtonLET`, the result hardly depends on the voxel size, and not on the electron production cut.

## Build

Works with unmodified OpenTOPAS. Add `scorers/` when you configure the build:

    cmake -DTOPAS_EXTENSIONS_DIR=/path/to/extension/scorers ...

## Use

    s:Sc/DLET/Quantity  = "ProtonLETMethodC"
    s:Sc/DLET/Component = "Phantom"
    s:Sc/DLET/WeightBy  = "dose"

| Parameter | Values | Default |
|---|---|---|
| `s:Sc/.../WeightBy` | `"dose"` (DLET), `"fluence"` or `"track"` (TLET) | `"dose"` |
| `b:Sc/.../IntegrateOverStep` | `"True"`, `"False"`: see "Stopping protons" | `"True"` |

Filters, parallel worlds, energy and time bins, and output after every run (also cumulative) work. Of the `Report` values, only `Sum` gives the LET, see [TODO.md](TODO.md). The options that belong to `ProtonLET` only (`UsePreStepLookup`, `MaxScoredLET`, `NeglectSecondariesBelowDensity`, `UseFluenceWeightedBelowDensity`) stop the run with an error.

Example: `examples/water_160MeV.txt`. It uses the default physics and scores all protons, so its DLET (about 1.1 keV/um at 10 cm depth) is higher than the values for primary protons under "Tests".

## What is scored

For every step of a proton:

- **LET:** electronic stopping power from Geant4 (`G4EmCalculator::ComputeElectronicDEDX`) at the mean of the kinetic energies before and after the step, or averaged over the step if it is long (see "Stopping protons").
- **Weight for DLET:** electronic energy loss of the step, which is the local deposit plus the kinetic energy of the delta electrons made in that step.
- **Weight for TLET:** step length.
- **Skipped:** steps ended by a nuclear interaction.
- **Statistical weights** of the particles (variance reduction, weighted phase space files) are taken into account.

The unit is MeV/mm/(g/cm3), which equals keV/um at a density of 1 g/cm3. It is the LET in the material of the voxel, not in water.

All protons are scored, primary and secondary. For primary protons only, add `s:Sc/DLET/OnlyIncludeParticlesOfGeneration = "Primary"`. Other ions are not scored.

## Stopping protons

Geant4 stops a proton in one long last step: about the last 50 um in water with `g4em-standard_opt3`. The LET changes a lot within that step, so the value at the mean energy is not the dose average, and method C as published gives a DLET that is too low around the end of range: 4 to 6% from the Bragg peak on, for 160 MeV protons in water with 1 mm bins.

With nuclear interactions and all protons scored, the effect is not limited to the end of range: DLET is also about 2% too low from 1 to 10 cm depth, probably because slow secondary protons stop at every depth.

By default, the scorer therefore averages the LET over the energies within every step that takes more than 10% of the proton energy. This is not part of the published method. For the method exactly as published, set

    b:Sc/DLET/IntegrateOverStep = "False"

`Ph/.../EMRoverRange` and `EMFinalRange` do not change this: they set the steps of electrons and positrons only.

## Tests

With OpenTOPAS 4.3 and Geant4 11.3.2. Unless stated: 160 MeV protons in water, electromagnetic physics only (`g4em-standard_opt3`), primary protons only.

- **Voxel size:** DLET at 10 cm depth is 0.726 keV/um with 5, 1 and 0.1 mm bins (built-in default: 0.774, 0.817, 1.193). From the Bragg peak to the distal edge, 1 mm and 0.1 mm bins agree within 0.4% (1.1% with `IntegrateOverStep = "False"`).
- **OpenShieldHIT:** DLET agrees within 1% from the entrance to the distal edge. With `IntegrateOverStep = "False"`, it is 3 to 6% lower from the Bragg peak on.
- **Parallel world:** identical to the same grid in the mass world (all protons, with nuclear interactions).
- **Water, lung, bone and air:** TLET agrees with energy loss divided by path length within 0.2% (1% in air).
- **Speed:** about 20% more CPU time than the built-in default with one DLET scorer, about the same as `UsePreStepLookup`.

Not tested yet: see [TODO.md](TODO.md).

## Fixed since the first draft

First draft: commit 58652e5, 2026-12-28. Results without energy or time bins, cumulative output or statistical weights have not changed.

- **Energy and time bins** (`EBins`, `TimeBins`): most bins contained the undivided sum instead of the LET.
- **Cumulative output** (`OutputAfterRunShouldAccumulate`): the LET was wrong from the second run on, half the right value after two equal runs.
- **Statistical weights** were ignored: every proton counted as 1. This matters with variance reduction and with weighted phase space files.

## License

MIT, see `LICENSE.txt`. Parts of the code are taken from the `ProtonLET` scorer of OpenTOPAS, which has the same license. This extension is not a product of the TOPAS Collaboration.
