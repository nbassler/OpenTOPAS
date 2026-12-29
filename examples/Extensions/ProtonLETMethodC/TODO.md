# Known limitations and TODO

For what has been fixed since the first draft, see [README.md](README.md).

## Options that do not give an LET or Qeff

"LET" below stands for both.

- **`Report`:** only `Sum` gives the LET. `Mean` is the LET divided by the number of histories. `Standard_Deviation`, `Variance`, `Second_Moment`, `Min` and `Max` belong to the sum before the division, not to the LET. `Count_In_Bin` and `Histories` are correct.
- **No statistical uncertainty of the LET.** Until there is one, repeat the run with other seeds and use the spread.
- **`RepeatSequenceUntil...`:** the limits are tested on the sum before the division, not on the LET.
- **`Ts/RestoreResultsFromFile`** does not work: the run stops with an error, because only the LET is written to file, not the sums it is made of.

## Scope

- The LET is the LET in the material of the voxel. There is no option for LET in water.

## Not tested

- Patient CT and spread-out Bragg peaks.
- EM physics lists other than `g4em-standard_opt3`. Only checked: the LET of a carbon beam in water with `IncludeIons` is also right with `g4em-standard_opt0`, `g4em-standard_opt4` and `g4em-livermore`, but not with `g4em-standard_WVI`, see [README.md](README.md).
- Stopping protons in other materials than water.
- Nuclear interactions against another code: the comparisons with OpenShieldHIT are for electromagnetic physics only.
- `Qeff` with ion beams, except for helium and carbon ions that stop completely in one bin without nuclear interactions.
- `IncludeIons` against another code. All comparisons are with Geant4 itself.

## To do

- Scorer for dirty dose.
- Give the statistical uncertainty of the LET and Qeff.
- Replace the numerical integration over the step (8 stopping power lookups) by the exact solution, as planned for [OpenShieldHIT](https://github.com/openshieldhit/openshieldhit/blob/main/docs/physics/let-averaging.md): tabulate G(E) = ∫ S dE and the range R(E) once per material. Then DLET of a step = ΔG/ΔE and TLET = ΔE/ΔR, for any step length. The closed form DLET = 2/3 S(E), TLET = 1/2 S(E) for a proton that stops from energy E is only the low-energy end of that table, where S is proportional to √E. It cannot be used for the whole last step in Geant4, which starts at about 1.5 MeV in water.
