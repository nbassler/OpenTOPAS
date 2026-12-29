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

#ifndef VScoreStepAverage_hh
#define VScoreStepAverage_hh

#include "VScoreStepWeight.hh"

class G4Material;
class G4ParticleDefinition;

// Average of a quantity over all steps, weighted by energy loss (dose) or step length (fluence).
// A derived class only has to give the average within one step.
class VScoreStepAverage : public VScoreStepWeight
{
public:
	VScoreStepAverage(TsParameterManager* pM, TsMaterialManager* mM, TsGeometryManager* gM, TsScoringManager* scM, TsExtensionManager* eM,
					  G4String scorerName, G4String quantity, G4String outFileName, G4bool isSubScorer);

	virtual ~VScoreStepAverage();

	G4bool ProcessHits(G4Step*, G4TouchableHistory*);
	G4int CombineSubScorers();
	void UpdateForNewRun(G4bool rebuiltSomeComponents);

protected:
	void Clear();

	// Average of the quantity between the kinetic energies before and after the step
	virtual G4double GetStepAverage(G4double preEnergy, G4double postEnergy, const G4ParticleDefinition* particle, const G4Material* material) const = 0;

	// True for the long steps at the end of a track, where the value at the mean energy is not good enough.
	// Always false with IntegrateTrackEnd = "False".
	G4bool NeedsIntegration(G4double preEnergy, G4double postEnergy) const;

	// Nodes (positive half) and weights of the Gauss-Legendre integration with 8 points
	static const G4double fNode[4];
	static const G4double fNodeWeight[4];

private:
	G4bool fIntegrateTrackEnd;

	// Only with OutputAfterRunShouldAccumulate: the numerator while fFirstMomentMap holds the average, see CombineSubScorers()
	G4bool fKeepNumerator;
	std::vector<G4double> fNumerator;
};
#endif
