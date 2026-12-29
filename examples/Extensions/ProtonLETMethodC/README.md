# LET and Qeff scorers for OpenTOPAS

Draft, not released. Known limitations: [TODO.md](TODO.md).

| Quantity | Scores |
|---|---|
| `ProtonLETMethodC` | dose-averaged and fluence-averaged LET, for protons and, if you ask for it, heavier ions |
| `Qeff` | dose-averaged and fluence-averaged Qeff = (z_eff/β)², for protons and, if you ask for it, heavier ions |

Both use the same steps and the same weights, so you can compare them directly. A scorer for dirty dose is planned.

**`ProtonLETMethodC`** is method C of Cortés-Giraldo and Carabe (2015), https://doi.org/10.1088/0031-9155/60/7/2645, plus a correction for the long last step of stopping protons. Compared with the built-in `ProtonLET`, the result hardly depends on the voxel size, and not on the electron production cut.

## Build

Works with unmodified OpenTOPAS. Add `scorers/` when you configure the build:

    cmake -DTOPAS_EXTENSIONS_DIR=/path/to/extension/scorers ...

## Use

    s:Sc/DLET/Quantity  = "ProtonLETMethodC"
    s:Sc/DLET/Component = "Phantom"
    s:Sc/DLET/WeightBy  = "dose"

    s:Sc/DQeff/Quantity  = "Qeff"
    s:Sc/DQeff/Component = "Phantom"
    s:Sc/DQeff/WeightBy  = "dose"

| Parameter | Values | Default |
|---|---|---|
| `s:Sc/.../WeightBy` | `"dose"` (DLET, DQeff), `"fluence"` or `"track"` (TLET, TQeff) | `"dose"` |
| `b:Sc/.../IntegrateTrackEnd` | `"True"`, `"False"`: integrate over the long steps in which a proton stops. Leave it on, see "Stopping protons" | `"True"` |
| `b:Sc/.../IncludeIons` | `"True"`, `"False"`: also score deuterons and all heavier ions | `"False"` |

Filters, parallel worlds, energy and time bins, and output after every run (also cumulative) work. Of the `Report` values, only `Sum` gives the LET or Qeff, see [TODO.md](TODO.md). The options that belong to `ProtonLET` only (`UsePreStepLookup`, `MaxScoredLET`, `NeglectSecondariesBelowDensity`, `UseFluenceWeightedBelowDensity`) stop the run with an error.

Example with both scorers: `examples/water_160MeV.txt`. It uses the default physics and scores all protons, so its DLET (about 1.1 keV/um at 10 cm depth) is higher than the values for primary protons under "Tests".

## What is scored

For every step of a proton (and of an ion with `IncludeIons`):

- **LET** (`ProtonLETMethodC`): electronic stopping power from Geant4 (`G4EmCalculator::ComputeElectronicDEDX`) at the mean of the kinetic energies before and after the step, or averaged over the step at the end of a track (see "Stopping protons").
- **Qeff:** (z_eff/β)², see "Qeff" below.
- **Weight for the dose average:** electronic energy loss of the step, which is the local deposit plus the kinetic energy of the delta electrons made in that step.
- **Weight for the fluence average:** step length.
- **Skipped:** steps ended by a nuclear interaction.
- **Statistical weights** of the particles (variance reduction, weighted phase space files) are taken into account.

The unit of the LET is MeV/mm/(g/cm3), which equals keV/um at a density of 1 g/cm3. It is the LET in the material of the voxel, not in water.

All protons are scored, primary and secondary. For primary protons only, add `s:Sc/DLET/OnlyIncludeParticlesOfGeneration = "Primary"`. Deuterons and heavier ions are not scored, unless you set `IncludeIons = "True"`.

With `IncludeIons`, the stopping power of an ion is that of Geant4 as well. The scorer tabulates it, relative to a proton of the same speed, when the first ion of a kind appears, for all materials of the geometry. It does not ask `G4EmCalculator` during a track, because for ions that would change the simulation.

Ions raise the dose-averaged LET a lot, although they give little dose. For 160 MeV protons in water, with the default physics of TOPAS:

| DLET in keV/um at a depth of | 1 cm | 10 cm | Bragg peak |
|---|---|---|---|
| Primary protons | 0.55 | 0.77 | 6.7 |
| All protons (default) | 0.82 | 1.17 | 6.8 |
| All protons and ions (`IncludeIons`) | about 5 | about 5 | 7.5 |

The last row depends on the nuclear models. The fluence average hardly changes (0.53, 0.55 and 0.56 keV/um at 1 cm). Always state which particles you scored.

Do not use `IncludeIons` with the physics list `g4em-standard_WVI`: for the ion model of that list (ATIMA), the stopping powers from `G4EmCalculator` are about 9% lower than those in the simulation.

## Qeff

Qeff = (z_eff/β)² describes how densely a particle ionises, like the LET, but it does not depend on the material. There are two reasons to try it instead of the LET:

- **RBE:** Qeff was better than the LET at predicting the survival of cells irradiated with protons in vitro (Kalholm et al. 2023, https://doi.org/10.1002/mp.16029). The best fits used primary protons only, while this scorer takes all protons by default. For primary protons only, add `s:Sc/DQeff/OnlyIncludeParticlesOfGeneration = "Primary"`.
- **Detector quenching:** Qeff is most likely also the better metric for the ionization quenching of detectors. This has been shown for optically stimulated luminescence detectors (Al2O3:C and Al2O3:C,Mg) in proton, helium and carbon beams: the fluence-averaged Qeff depended less on the type of ion than the fluence-averaged or dose-averaged LET, and gave the best dose after the quenching correction (Christensen et al. 2023, https://doi.org/10.1088/1361-6560/acdfb0; review: Christensen et al. 2024, https://doi.org/10.1016/j.radmeas.2024.107270). For this use, set `WeightBy = "fluence"`, and for ion beams also `IncludeIons = "True"`.

β is the speed of the particle relative to light, and z_eff its effective charge according to Barkas:

    z_eff = z (1 - exp(-125 β z^(-2/3)))

Always state which particles you scored, because the dose average depends strongly on it. For 160 MeV protons in water, with the default physics of TOPAS:

| DQeff at a depth of | 1 cm | 10 cm | Bragg peak |
|---|---|---|---|
| Primary protons | 4.1 | 6.2 | 116 |
| All protons (default) | 10.2 | 14.7 | 118 |
| All protons and ions (`IncludeIons`) | 171 | 182 | 171 |

Ions from nuclear reactions give little dose, but their Qeff is in the thousands and more. The last row therefore depends on the nuclear models. The fluence average changes much less (3.8, 4.1 and 4.4 at 1 cm).

## Stopping protons

Geant4 takes the end of a proton track in very long steps. In water with `g4em-standard_opt3`, the last 50 um or so are one single step, from about 1.5 MeV to zero. LET and Qeff change steeply there, so their value at the mean energy of the step is not their average over the step.

Both scorers therefore integrate over the energies within these steps, down to zero. This is on by default (`IntegrateTrackEnd = "True"`), and **you should leave it on**. Without it, for 160 MeV protons in water with 1 mm bins:

| Too low by | DLET | DQeff |
|---|---|---|
| From the Bragg peak on | 4 to 6% | 20 to 25% |
| In front of the Bragg peak, all protons scored | about 2% | 9 to 16% |

The effect in front of the Bragg peak probably comes from slow secondary protons, which stop at every depth.

The setting only matters at the end of a track. It applies to steps that take at least 10% of the proton energy: most of the effect comes from the very last step, the rest from the few long steps before it, below 4 MeV (about the last 0.25 mm in water). Everything above 4 MeV changes the averages by less than 0.1%.

The only reason to switch it off is to compare with method C exactly as published, or with a code that uses the value at the mean energy:

    b:Sc/DLET/IntegrateTrackEnd = "False"

`Ph/.../EMRoverRange` and `EMFinalRange` do not change this: they set the steps of electrons and positrons only.

## Tests

With OpenTOPAS 4.3 and Geant4 11.3.2. Unless stated: 160 MeV protons in water, electromagnetic physics only (`g4em-standard_opt3`), primary protons only.

Both scorers:

- **The simulation itself does not change:** with one thread and the same seed, the dose is bit-identical with and without the scorers, also with `IncludeIons` (default physics; water, plexiglass, and layers of water, bone, lung and plexiglass; `ProtonLETMethodC` also with a carbon beam in water).

LET:

- **Voxel size:** DLET at 10 cm depth is 0.726 keV/um with 5, 1 and 0.1 mm bins (built-in default: 0.774, 0.817, 1.193). From the Bragg peak to the distal edge, 1 mm and 0.1 mm bins agree within 0.4% (1.1% with `IntegrateTrackEnd = "False"`).
- **OpenShieldHIT:** DLET agrees within 1% from the entrance to the distal edge. With `IntegrateTrackEnd = "False"`, it is 3 to 6% lower from the Bragg peak on.
- **Parallel world:** identical to the same grid in the mass world (all protons, with nuclear interactions).
- **Water, lung, bone and air:** TLET agrees with energy loss divided by path length within 0.2% (1% in air).
- **Ions that stop completely** (`IncludeIons`): for deuterons, helium-3, helium-4, lithium-7, carbon-12 and oxygen-16 in water, DLET agrees with the average of the Geant4 stopping power over the energy within 0.01%, TLET within 0.2%.
- **Helium and carbon beams** (`IncludeIons`; water, bone and plexiglass): from the entrance to the Bragg peak, TLET agrees with energy loss divided by path length within 0.2% on average, and within 1% in every 1 mm bin.
- **Parallel world with `IncludeIons`:** identical to the same grid in the mass world.
- **Speed:** about 20% more CPU time than the built-in default with one DLET scorer, about the same as `UsePreStepLookup`.

Qeff:

- **Particles that stop completely**, for which DQeff is known exactly (the mean of Qeff over the energy): 10 MeV protons, 200 MeV helium and 1200 MeV carbon ions agree within 0.02%, with normal and with very short steps.
- **Voxel size:** DQeff with 1 mm and 0.1 mm bins agrees within 1.5%, from 6 mm in front of the Bragg peak to 20% of the peak dose behind it.
- **OpenShieldHIT:** DQeff and TQeff agree within 0.3% up to 15 cm depth. From the Bragg peak on, OpenShieldHIT is lower, by about 10% for DQeff and 4 to 6% for TQeff. The reason is that OpenShieldHIT leaves out the last 25 keV of every proton in Qeff ([issue 376](https://github.com/openshieldhit/openshieldhit/issues/376)): for protons that stop completely, its DQeff is 8 to 10% below the exact value.
- **Parallel world:** identical to the same grid in the mass world, with and without ions.
- **Energy bins, cumulative output:** identical to separate scorers.

Not tested yet: see [TODO.md](TODO.md).

## Changes since the first draft

First draft: commit 58652e5, 2026-12-28. Results without energy or time bins, cumulative output or statistical weights have not changed.

- **New option:** `IncludeIons`, for both scorers. The default is still all protons, and the results without the option have not changed.
- **New scorer:** `Qeff`. The sub-scorer `ProtonLETMethodC_Denominator` is now called `StepAverage_Denominator`.
- **Renamed:** `IntegrateOverStep` is now `IntegrateTrackEnd`. The old name stops the run with an error.
- **Energy and time bins** (`EBins`, `TimeBins`): most bins contained the undivided sum instead of the LET.
- **Cumulative output** (`OutputAfterRunShouldAccumulate`): the LET was wrong from the second run on, half the right value after two equal runs.
- **Statistical weights** were ignored: every proton counted as 1. This matters with variance reduction and with weighted phase space files.

## License

MIT, see `LICENSE.txt`. Parts of the code are taken from the `ProtonLET` scorer of OpenTOPAS, which has the same license. This extension is not a product of the TOPAS Collaboration.
