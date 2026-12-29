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
// Not in the paper: Geant4 stops a proton in one long last step, where the LET at the mean energy is not the average
// LET. By default, the LET is therefore averaged over the energies within long steps. IntegrateOverStep = "False" gives
// the method as published.

#include "ScoreProtonLETMethodC.hh"

#include "TsParameterManager.hh"

#include "G4EmCalculator.hh"
#include "G4Material.hh"
#include "G4Proton.hh"
#include "G4Step.hh"

ScoreProtonLETMethodC::ScoreProtonLETMethodC(TsParameterManager* pM, TsMaterialManager* mM, TsGeometryManager* gM, TsScoringManager* scM, TsExtensionManager* eM,
											 G4String scorerName, G4String quantity, G4String outFileName, G4bool isSubScorer)
: VScoreProtonLETMethodC(pM, mM, gM, scM, eM, scorerName, quantity, outFileName, isSubScorer), fEmCalculator(new G4EmCalculator()),
  fIntegrateOverStep(true), fKeepNumerator(false)
{
	SetUnit("MeV/mm/(g/cm3)");

	// Stop if a ProtonLET option is left over from another parameter file, instead of ignoring it silently
	for (const char* option : {"UsePreStepLookup", "MaxScoredLET", "NeglectSecondariesBelowDensity", "UseFluenceWeightedBelowDensity"}) {
		if (fPm->ParameterExists(GetFullParmName(option))) {
			G4cerr << "Topas is exiting due to a serious error in scoring setup." << G4endl;
			G4cerr << GetFullParmName(option) << " is an option of ProtonLET and has no meaning for ProtonLETMethodC." << G4endl;
			fPm->AbortSession(1);
		}
	}

	if (fPm->ParameterExists(GetFullParmName("IntegrateOverStep")))
		fIntegrateOverStep = fPm->GetBooleanParameter(GetFullParmName("IntegrateOverStep"));

	if (fPm->ParameterExists(GetFullParmName("OutputAfterRunShouldAccumulate")))
		fKeepNumerator = fPm->GetBooleanParameter(GetFullParmName("OutputAfterRunShouldAccumulate"));

	InstantiateSubScorer("ProtonLETMethodC_Denominator", outFileName, "Denominator");
}


ScoreProtonLETMethodC::~ScoreProtonLETMethodC()
{
	delete fEmCalculator;
}


G4bool ScoreProtonLETMethodC::ProcessHits(G4Step* aStep, G4TouchableHistory*)
{
	if (!fIsActive) {
		fSkippedWhileInactive++;
		return false;
	}

	G4double weight = GetStepWeight(aStep);
	if (weight <= 0.)
		return false;

	const G4StepPoint* pre = aStep->GetPreStepPoint();
	const G4Material* material = pre->GetMaterial();
	G4double let = GetStepLET(pre->GetKineticEnergy(), aStep->GetPostStepPoint()->GetKineticEnergy(), material) / material->GetDensity();

	AccumulateHit(aStep, weight * let);
	return true;
}


G4double ScoreProtonLETMethodC::GetStepLET(G4double preEnergy, G4double postEnergy, const G4Material* material) const
{
	G4double meanEnergy = 0.5 * (preEnergy + postEnergy);
	G4double halfWidth = 0.5 * (preEnergy - postEnergy);

	// Below 10% energy loss, the value at the mean energy differs from the average by less than 0.1%
	if (!fIntegrateOverStep || halfWidth < 0.05 * preEnergy)
		return fEmCalculator->ComputeElectronicDEDX(meanEnergy, G4Proton::Definition(), material);

	// Gauss-Legendre integration with 8 points over the energies in the step.
	// Dose average: mean of S over energy. Fluence average: energy loss / path length = 1 / (mean of 1/S over energy).
	// TODO: replace this by the exact solution, as planned for OpenShieldHIT (docs/physics/let-averaging.md there).
	// Tabulate G(E) = integral of S dE and the range R(E) once per material, with S ~ sqrt(E) below the table. Then
	// dose average = (G(pre) - G(post)) / (pre - post), fluence average = (pre - post) / (R(pre) - R(post)).
	static const G4double node[4] = {0.1834346424956498, 0.5255324099163290, 0.7966664774136267, 0.9602898564975363};
	static const G4double nodeWeight[4] = {0.3626837833783620, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763};

	G4double sum = 0.;
	for (G4int i = 0; i < 4; i++) {
		for (G4double sign : {-1., 1.}) {
			G4double dEdx = fEmCalculator->ComputeElectronicDEDX(meanEnergy + sign*node[i]*halfWidth, G4Proton::Definition(), material);
			sum += 0.5 * nodeWeight[i] * (fDoseWeighted ? dEdx : 1./dEdx);
		}
	}
	return fDoseWeighted ? sum : 1./sum;
}


G4int ScoreProtonLETMethodC::CombineSubScorers()
{
	G4int counter = 0;

	// The numerator is divided in place. Keep a copy if the next run is to be added to it.
	if (fKeepNumerator)
		fNumerator = fFirstMomentMap;

	// All bins, not only the fNDivisions spatial ones: with EBins or TimeBins there are more
	TsVBinnedScorer* denomScorer = dynamic_cast<TsVBinnedScorer*>(GetSubScorer("Denominator"));
	for (std::size_t index = 0; index < fFirstMomentMap.size(); index++) {
		if (denomScorer->fFirstMomentMap[index] == 0.) {
			fFirstMomentMap[index] = 0;
			counter++;
		} else {
			fFirstMomentMap[index] = fFirstMomentMap[index] / denomScorer->fFirstMomentMap[index];
		}
	}

	return counter;
}


void ScoreProtonLETMethodC::UpdateForNewRun(G4bool rebuiltSomeComponents)
{
	// Put the numerator back, so that the next run is added to it and not to the LET
	if (!fNumerator.empty()) {
		fFirstMomentMap.swap(fNumerator);
		fNumerator.clear();
	}

	VScoreProtonLETMethodC::UpdateForNewRun(rebuiltSomeComponents);
}


void ScoreProtonLETMethodC::Clear()
{
	fNumerator.clear();
	VScoreProtonLETMethodC::Clear();
}
