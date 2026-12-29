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

#include "VScoreStepAverage.hh"

#include "TsParameterManager.hh"

#include "G4Step.hh"

const G4double VScoreStepAverage::fNode[4] = {0.1834346424956498, 0.5255324099163290, 0.7966664774136267, 0.9602898564975363};
const G4double VScoreStepAverage::fNodeWeight[4] = {0.3626837833783620, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763};

VScoreStepAverage::VScoreStepAverage(TsParameterManager* pM, TsMaterialManager* mM, TsGeometryManager* gM, TsScoringManager* scM, TsExtensionManager* eM,
									 G4String scorerName, G4String quantity, G4String outFileName, G4bool isSubScorer)
: VScoreStepWeight(pM, mM, gM, scM, eM, scorerName, quantity, outFileName, isSubScorer), fIntegrateTrackEnd(true), fKeepNumerator(false)
{
	// Stop if a ProtonLET option is left over from another parameter file, instead of ignoring it silently
	for (const char* option : {"UsePreStepLookup", "MaxScoredLET", "NeglectSecondariesBelowDensity", "UseFluenceWeightedBelowDensity"}) {
		if (fPm->ParameterExists(GetFullParmName(option))) {
			G4cerr << "Topas is exiting due to a serious error in scoring setup." << G4endl;
			G4cerr << GetFullParmName(option) << " is an option of ProtonLET and has no meaning for " << quantity << "." << G4endl;
			fPm->AbortSession(1);
		}
	}

	if (fPm->ParameterExists(GetFullParmName("IntegrateOverStep"))) {
		G4cerr << "Topas is exiting due to a serious error in scoring setup." << G4endl;
		G4cerr << GetFullParmName("IntegrateOverStep") << " has been renamed to IntegrateTrackEnd." << G4endl;
		fPm->AbortSession(1);
	}

	if (fPm->ParameterExists(GetFullParmName("IntegrateTrackEnd")))
		fIntegrateTrackEnd = fPm->GetBooleanParameter(GetFullParmName("IntegrateTrackEnd"));

	if (fPm->ParameterExists(GetFullParmName("OutputAfterRunShouldAccumulate")))
		fKeepNumerator = fPm->GetBooleanParameter(GetFullParmName("OutputAfterRunShouldAccumulate"));

	InstantiateSubScorer("StepAverage_Denominator", outFileName, "Denominator");
}


VScoreStepAverage::~VScoreStepAverage()
{;}


G4bool VScoreStepAverage::ProcessHits(G4Step* aStep, G4TouchableHistory*)
{
	if (!fIsActive) {
		fSkippedWhileInactive++;
		return false;
	}

	G4double weight = GetStepWeight(aStep);
	if (weight <= 0.)
		return false;

	const G4StepPoint* pre = aStep->GetPreStepPoint();
	G4double average = GetStepAverage(pre->GetKineticEnergy(), aStep->GetPostStepPoint()->GetKineticEnergy(),
									  aStep->GetTrack()->GetParticleDefinition(), pre->GetMaterial());

	AccumulateHit(aStep, weight * average);
	return true;
}


G4bool VScoreStepAverage::NeedsIntegration(G4double preEnergy, G4double postEnergy) const
{
	// Steps that take 10% of the energy or more. Shorter steps: the value at the mean energy differs from the average by
	// less than 0.1%. In practice this matters below 4 MeV only (protons): most of it is the very last step, the rest are
	// the few long steps just before it. Faster protons also have such steps in large voxels, but there it changes little.
	return fIntegrateTrackEnd && 0.5 * (preEnergy - postEnergy) >= 0.05 * preEnergy;
}


G4int VScoreStepAverage::CombineSubScorers()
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


void VScoreStepAverage::UpdateForNewRun(G4bool rebuiltSomeComponents)
{
	// Put the numerator back, so that the next run is added to it and not to the average
	if (!fNumerator.empty()) {
		fFirstMomentMap.swap(fNumerator);
		fNumerator.clear();
	}

	VScoreStepWeight::UpdateForNewRun(rebuiltSomeComponents);
}


void VScoreStepAverage::Clear()
{
	fNumerator.clear();
	VScoreStepWeight::Clear();
}
