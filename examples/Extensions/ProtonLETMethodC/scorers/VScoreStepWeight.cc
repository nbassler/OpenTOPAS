// Extra Class for ProtonLETMethodC and Qeff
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

#include "VScoreStepWeight.hh"

#include "TsParameterManager.hh"

#include "G4Electron.hh"
#include "G4Proton.hh"
#include "G4Step.hh"
#include "G4SystemOfUnits.hh"
#include "G4VProcess.hh"

VScoreStepWeight::VScoreStepWeight(TsParameterManager* pM, TsMaterialManager* mM, TsGeometryManager* gM, TsScoringManager* scM, TsExtensionManager* eM,
								   G4String scorerName, G4String quantity, G4String outFileName, G4bool isSubScorer)
: TsVBinnedScorer(pM, mM, gM, scM, eM, scorerName, quantity, outFileName, isSubScorer), fDoseWeighted(true), fIncludeIons(false)
{
	G4String weightType = "dose";
	if (fPm->ParameterExists(GetFullParmName("WeightBy")))
		weightType = fPm->GetStringParameter(GetFullParmName("WeightBy"));
	G4StrUtil::to_lower(weightType);

	if (weightType == "dose") {
		fDoseWeighted = true;
	} else if (weightType == "fluence" || weightType == "track") {
		fDoseWeighted = false;
	} else {
		G4cerr << "Topas is exiting due to a serious error in scoring setup." << G4endl;
		G4cerr << GetFullParmName("WeightBy") << " refers to an unknown weighting: " << weightType << G4endl;
		fPm->AbortSession(1);
	}

	if (fPm->ParameterExists(GetFullParmName("IncludeIons")))
		fIncludeIons = fPm->GetBooleanParameter(GetFullParmName("IncludeIons"));
}


VScoreStepWeight::~VScoreStepWeight()
{;}


G4double VScoreStepWeight::GetStepWeight(const G4Step* aStep) const
{
	const G4ParticleDefinition* particle = aStep->GetTrack()->GetParticleDefinition();
	if (particle != G4Proton::Definition() && !(fIncludeIons && particle->GetAtomicNumber() > 0))
		return 0.;

	if (aStep->GetStepLength() <= 0.)
		return 0.;

	// The energy after a nuclear interaction says nothing about the electronic energy loss along the step.
	const G4VProcess* process = aStep->GetPostStepPoint()->GetProcessDefinedStep();
	if (process && process->GetProcessType() == fHadronic)
		return 0.;

	// Statistical weight, not 1 with variance reduction or a weighted phase space
	G4double trackWeight = aStep->GetPreStepPoint()->GetWeight();

	if (!fDoseWeighted)
		return trackWeight * aStep->GetStepLength()/mm;

	// Electronic energy loss: local deposit plus the kinetic energy of the delta electrons made in this step.
	// Do not use aStep->GetSecondaryInCurrentStep(): in a parallel world, aStep is a copy of the real step, and
	// that call would return all secondaries of the track so far. The track's own step is always the real one.
	// Each delta electron has its own statistical weight, which differs from that of its parent if it was split.
	G4double energyLoss = trackWeight * aStep->GetTotalEnergyDeposit();
	for (const G4Track* secondary : *aStep->GetTrack()->GetStep()->GetSecondaryInCurrentStep())
		if (secondary->GetParticleDefinition() == G4Electron::Definition())
			energyLoss += secondary->GetWeight() * secondary->GetKineticEnergy();

	return energyLoss/MeV;
}
