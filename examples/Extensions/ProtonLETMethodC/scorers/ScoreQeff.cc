// Scorer for Qeff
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
// Dose-averaged (WeightBy = "dose") or fluence-averaged ("fluence") Qeff = (z_eff / beta)^2, see
// F Kalholm, L Grzanka, I Toma-Dasu and N Bassler, Med Phys 50 (2023) 651, https://doi.org/10.1002/mp.16029
//
// z_eff is the effective charge of Barkas, z_eff = z (1 - exp(-125 beta z^(-2/3))), and beta the speed relative to light.
// Qeff has no unit and does not depend on the material.
//
// The steps and their weights are the same as for ProtonLETMethodC. Qeff changes roughly as 1/energy, much faster than
// the LET. In the last step of a stopping proton, the value at the mean energy is only about half of the dose average.
// Qeff is therefore averaged over the energies within the long steps at the end of a track, unless
// IntegrateTrackEnd = "False".

#include "ScoreQeff.hh"

#include "G4EmCalculator.hh"
#include "G4ParticleDefinition.hh"
#include "G4Proton.hh"

#include <cmath>

ScoreQeff::ScoreQeff(TsParameterManager* pM, TsMaterialManager* mM, TsGeometryManager* gM, TsScoringManager* scM, TsExtensionManager* eM,
					 G4String scorerName, G4String quantity, G4String outFileName, G4bool isSubScorer)
: VScoreStepAverage(pM, mM, gM, scM, eM, scorerName, quantity, outFileName, isSubScorer), fEmCalculator(new G4EmCalculator())
{
	SetUnit("");
}


ScoreQeff::~ScoreQeff()
{
	delete fEmCalculator;
}


G4double ScoreQeff::GetBeta(G4double energy, const G4ParticleDefinition* particle)
{
	G4double mass = particle->GetPDGMass();
	return std::sqrt(energy * (energy + 2.*mass)) / (energy + mass);
}


G4double ScoreQeff::GetEffectiveCharge(G4double beta, const G4ParticleDefinition* particle)
{
	G4double z = particle->GetAtomicNumber();
	return -z * std::expm1(-125. * beta / std::cbrt(z*z));
}


G4double ScoreQeff::GetQeff(G4double energy, const G4ParticleDefinition* particle)
{
	G4double beta = GetBeta(energy, particle);
	G4double zEff = GetEffectiveCharge(beta, particle);
	return zEff * zEff / (beta * beta);
}


G4double ScoreQeff::GetStoppingPower(G4double energy, const G4ParticleDefinition* particle, const G4Material* material) const
{
	const G4ParticleDefinition* proton = G4Proton::Definition();
	if (particle == proton)
		return fEmCalculator->ComputeElectronicDEDX(energy, proton, material);

	// Never ask G4EmCalculator for ions: that changes the state of the physics models, and thereby the transport.
	// Use a proton of the same speed instead. Only the ratio between energies in the same step matters here.
	G4double beta = GetBeta(energy, particle);
	G4double chargeRatio = GetEffectiveCharge(beta, particle) / GetEffectiveCharge(beta, proton);
	G4double protonEnergy = energy * proton->GetPDGMass() / particle->GetPDGMass();
	return chargeRatio * chargeRatio * fEmCalculator->ComputeElectronicDEDX(protonEnergy, proton, material);
}


G4double ScoreQeff::GetStepAverage(G4double preEnergy, G4double postEnergy, const G4ParticleDefinition* particle, const G4Material* material) const
{
	if (!NeedsIntegration(preEnergy, postEnergy))
		return GetQeff(0.5 * (preEnergy + postEnergy), particle);

	// Dose average: mean of Qeff over energy. Fluence average: the same, with the path length per energy, 1/S, as weight.
	// Integrated over t = sqrt(energy), dE = 2 t dt, because Qeff as a function of energy is too steep near zero.
	G4double tMean = 0.5 * (std::sqrt(preEnergy) + std::sqrt(postEnergy));
	G4double tHalfWidth = 0.5 * (std::sqrt(preEnergy) - std::sqrt(postEnergy));

	G4double sum = 0.;
	G4double sumOfWeights = 0.;
	for (G4int i = 0; i < 4; i++) {
		for (G4double sign : {-1., 1.}) {
			G4double t = tMean + sign*fNode[i]*tHalfWidth;
			G4double weight = fNodeWeight[i] * t;
			if (!fDoseWeighted)
				weight /= GetStoppingPower(t*t, particle, material);
			sum += weight * GetQeff(t*t, particle);
			sumOfWeights += weight;
		}
	}
	return sum / sumOfWeights;
}
