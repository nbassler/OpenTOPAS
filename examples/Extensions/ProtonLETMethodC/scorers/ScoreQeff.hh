//
// ********************************************************************
// *                                                                  *
// * Copyright 2026 Niels Bassler                                     *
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

#ifndef ScoreQeff_hh
#define ScoreQeff_hh

#include "VScoreStepAverage.hh"

class G4EmCalculator;

class ScoreQeff : public VScoreStepAverage
{
public:
	ScoreQeff(TsParameterManager* pM, TsMaterialManager* mM, TsGeometryManager* gM, TsScoringManager* scM, TsExtensionManager* eM,
			  G4String scorerName, G4String quantity, G4String outFileName, G4bool isSubScorer);

	virtual ~ScoreQeff();

protected:
	G4double GetStepAverage(G4double preEnergy, G4double postEnergy, const G4ParticleDefinition* particle, const G4Material* material) const;

private:
	static G4double GetBeta(G4double energy, const G4ParticleDefinition* particle);
	static G4double GetEffectiveCharge(G4double beta, const G4ParticleDefinition* particle);
	static G4double GetQeff(G4double energy, const G4ParticleDefinition* particle);

	// Electronic stopping power, for ions scaled from that of protons
	G4double GetStoppingPower(G4double energy, const G4ParticleDefinition* particle, const G4Material* material) const;

	G4EmCalculator* fEmCalculator;
};
#endif
