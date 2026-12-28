# ProtonLETMethodC: a proton LET scorer for OpenTOPAS

Draft, not released.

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

The usual scorer options (output, filters, parallel worlds) work as for `ProtonLET`. The options that belong to `ProtonLET` only (`UsePreStepLookup`, `MaxScoredLET`, `NeglectSecondariesBelowDensity`, `UseFluenceWeightedBelowDensity`) stop the run with an error.

Example: `examples/water_160MeV.txt`.

## What is scored

For every step of a proton:

- **LET:** electronic stopping power from Geant4 (`G4EmCalculator::ComputeElectronicDEDX`) at the mean of the kinetic energies before and after the step, or averaged over the step if it is long (see "Stopping protons").
- **Weight for DLET:** electronic energy loss of the step, which is the local deposit plus the kinetic energy of the delta electrons made in that step.
- **Weight for TLET:** step length.
- **Skipped:** steps ended by a nuclear interaction.

The unit is MeV/mm/(g/cm3), which equals keV/um at a density of 1 g/cm3. It is the LET in the material of the voxel, not in water.

All protons are scored, primary and secondary. For primary protons only, add `s:Sc/DLET/OnlyIncludeParticlesOfGeneration = "Primary"`. Other ions are not scored.

## Stopping protons

Geant4 stops a proton in one long last step: about the last 50 um in water with `g4em-standard_opt3`. The LET changes a lot within that step, so the value at the mean energy is not the dose average, and method C as published gives a DLET that is too low around the end of range: 4 to 6% from the Bragg peak on, for 160 MeV protons in water with 1 mm bins.

By default, the scorer therefore averages the LET over the energies within every step that takes more than 10% of the proton energy. This is not part of the published method. For the method exactly as published, set

    b:Sc/DLET/IntegrateOverStep = "False"

`Ph/.../EMRoverRange` and `EMFinalRange` do not change this: they set the steps of electrons and positrons only.

## Tests

With OpenTOPAS 4.3 and Geant4 11.3.2, 160 MeV protons in water unless stated:

- **Voxel size:** DLET at 10 cm depth is 0.726 keV/um with 5, 1 and 0.1 mm bins (built-in default: 0.774, 0.817, 1.193). From the Bragg peak to the distal edge, 1 mm and 0.1 mm bins agree within 0.4% (1.1% with `IntegrateOverStep = "False"`).
- **OpenShieldHIT:** DLET agrees within 1% from the entrance to the distal edge. With `IntegrateOverStep = "False"`, it is 3 to 6% lower from the Bragg peak on.
- **Parallel world:** identical to the same grid in the mass world.
- **Water, lung, bone and air:** TLET agrees with energy loss divided by path length within 0.2% (1% in air).
- **Speed:** about 20% more CPU time than the built-in default with one DLET scorer, about the same as `UsePreStepLookup`.

Not tested yet: patient CT, spread-out Bragg peaks, other EM physics lists.

## TODO

- Replace the numerical integration over the step (8 stopping power lookups) by the exact solution, as planned for [OpenShieldHIT](https://github.com/openshieldhit/openshieldhit/blob/main/docs/physics/let-averaging.md): tabulate G(E) = ∫ S dE and the range R(E) once per material. Then DLET of a step = ΔG/ΔE and TLET = ΔE/ΔR, for any step length. The closed form DLET = 2/3 S(E), TLET = 1/2 S(E) for a proton that stops from energy E is only the low-energy end of that table, where S is proportional to √E. It cannot be used for the whole last step in Geant4, which starts at about 1.5 MeV in water.

## License

MIT, the same as OpenTOPAS. See `LICENSE.txt`.
