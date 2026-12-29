// Scorer for ProtonLETMethodC
//
// ********************************************************************
// *                                                                  *
// * Copyright 2026 Niels Bassler                                     *
// * Parts from OpenTOPAS:                                            *
// * Copyright 2026 The TOPAS Collaboration                           *
// * Copyright 2022 The TOPAS Collaboration                           *
// *                                                                  *
// * Permission is hereby granted, free of charge, to any person      *
// * obtaining a copy of this software and associated documentation   *
// * files (the "Software"), to deal in the Software without          *
// * restriction, including without limitation the rights to use,     *
// * copy, modify, merge, publish, distribute, sublicense, and/or     *
// * sell copies of the Software, and to permit persons to whom the   *
// * Software is furnished to do so, subject to the following         *
// * conditions:                                                      *
// *                                                                  *
// * The above copyright notice and this permission notice shall be   *
// * included in all copies or substantial portions of the Software.  *
// *                                                                  *
// * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND,  *
// * EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES  *
// * OF MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND         *
// * NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT      *
// * HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY,     *
// * WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING     *
// * FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR    *
// * OTHER DEALINGS IN THE SOFTWARE.                                  *
// *                                                                  *
// ********************************************************************
//
// Dose-averaged (WeightBy = "dose") or fluence-averaged ("fluence") proton LET, method C of
// M A Cortes-Giraldo and A Carabe, Phys Med Biol 60 (2015) 2645, https://doi.org/10.1088/0031-9155/60/7/2645
//
// The LET of a step is the electronic stopping power, computed by Geant4, at the mean of the kinetic energies before
// and after the step. The weight is the electronic energy loss of the step, or the step length. Steps ended by a
// nuclear interaction are not scored.
//
// Not in the paper: Geant4 stops a proton in one long last step, after a few other long ones. There, the LET at the mean
// energy is not the average LET. By default, the LET is therefore averaged over the energies within these steps.
// IntegrateTrackEnd = "False" gives the method as published.
//
// Also not in the paper: with IncludeIons = "True", deuterons and all heavier ions are scored as well.

#include "ScoreProtonLETMethodC.hh"

#include "IonStoppingPowerRatio.hh"

#include "G4EmCalculator.hh"
#include "G4Material.hh"
#include "G4ParticleDefinition.hh"
#include "G4Proton.hh"

ScoreProtonLETMethodC::ScoreProtonLETMethodC(TsParameterManager* pM, TsMaterialManager* mM, TsGeometryManager* gM, TsScoringManager* scM, TsExtensionManager* eM,
											 G4String scorerName, G4String quantity, G4String outFileName, G4bool isSubScorer)
: VScoreStepAverage(pM, mM, gM, scM, eM, scorerName, quantity, outFileName, isSubScorer), fEmCalculator(new G4EmCalculator()), fIonRatio(nullptr)
{
	SetUnit("MeV/mm/(g/cm3)");

	if (fIncludeIons)
		fIonRatio = new IonStoppingPowerRatio();
}


ScoreProtonLETMethodC::~ScoreProtonLETMethodC()
{
	delete fIonRatio;
	delete fEmCalculator;
}


void ScoreProtonLETMethodC::UserHookForBeginOfTrack(const G4Track* aTrack)
{
	if (fIonRatio)
		fIonRatio->Prepare(aTrack);
}


G4double ScoreProtonLETMethodC::GetStoppingPower(G4double energy, const G4ParticleDefinition* particle, const G4Material* material) const
{
	const G4ParticleDefinition* proton = G4Proton::Definition();
	if (particle == proton)
		return fEmCalculator->ComputeElectronicDEDX(energy, proton, material);

	// Never ask G4EmCalculator for ions here, see IonStoppingPowerRatio.hh
	G4double protonEnergy = energy * proton->GetPDGMass() / particle->GetPDGMass();
	return fIonRatio->GetRatio(protonEnergy, particle, material) * fEmCalculator->ComputeElectronicDEDX(protonEnergy, proton, material);
}


G4double ScoreProtonLETMethodC::GetStepAverage(G4double preEnergy, G4double postEnergy, const G4ParticleDefinition* particle, const G4Material* material) const
{
	G4double meanEnergy = 0.5 * (preEnergy + postEnergy);
	G4double halfWidth = 0.5 * (preEnergy - postEnergy);

	if (!NeedsIntegration(preEnergy, postEnergy))
		return GetStoppingPower(meanEnergy, particle, material) / material->GetDensity();

	// Dose average: mean of S over energy. Fluence average: energy loss / path length = 1 / (mean of 1/S over energy).
	// TODO: replace this by the exact solution, as planned for OpenShieldHIT (docs/physics/let-averaging.md there).
	// Tabulate G(E) = integral of S dE and the range R(E) once per material, with S ~ sqrt(E) below the table. Then
	// dose average = (G(pre) - G(post)) / (pre - post), fluence average = (pre - post) / (R(pre) - R(post)).
	G4double sum = 0.;
	for (G4int i = 0; i < 4; i++) {
		for (G4double sign : {-1., 1.}) {
			G4double dEdx = GetStoppingPower(meanEnergy + sign*fNode[i]*halfWidth, particle, material);
			sum += 0.5 * fNodeWeight[i] * (fDoseWeighted ? dEdx : 1./dEdx);
		}
	}
	return (fDoseWeighted ? sum : 1./sum) / material->GetDensity();
}
