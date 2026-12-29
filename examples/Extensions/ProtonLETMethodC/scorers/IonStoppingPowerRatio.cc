// Extra Class for ProtonLETMethodC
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

#include "IonStoppingPowerRatio.hh"

#include "G4EmCalculator.hh"
#include "G4Material.hh"
#include "G4MaterialCutsCouple.hh"
#include "G4ParticleDefinition.hh"
#include "G4ProductionCutsTable.hh"
#include "G4Proton.hh"
#include "G4SystemOfUnits.hh"
#include "G4Track.hh"

#include <algorithm>
#include <cmath>

namespace {
	// Energies of the proton of the same speed: 1 keV to 1 GeV in steps of 5%. The ratio is constant outside.
	const G4double kMinEnergy = 1.*keV;
	const G4double kLogStep = std::log(1.05);
	const std::size_t kNumberOfEnergies = 285;
}

IonStoppingPowerRatio::IonStoppingPowerRatio() : fEmCalculator(new G4EmCalculator())
{;}


IonStoppingPowerRatio::~IonStoppingPowerRatio()
{
	delete fEmCalculator;
}


G4int IonStoppingPowerRatio::GetSpecies(const G4ParticleDefinition* ion)
{
	// At the same speed, the stopping power depends on the charge and not on the mass. Exception: Geant4 has a model of
	// its own for the alpha particle, and uses another one for the other isotopes of helium.
	return ion->GetParticleName() == "alpha" ? 0 : ion->GetAtomicNumber();
}


G4bool IonStoppingPowerRatio::HaveSameComposition(const G4Material* a, const G4Material* b)
{
	// In patient geometries, thousands of materials differ in density only. They have the same ratio.
	if (a->GetNumberOfElements() != b->GetNumberOfElements() || a->GetState() != b->GetState() ||
		std::abs(a->GetIonisation()->GetMeanExcitationEnergy() - b->GetIonisation()->GetMeanExcitationEnergy()) > 1.e-6*eV)
		return false;

	for (std::size_t i = 0; i < a->GetNumberOfElements(); i++)
		if (a->GetElement(i) != b->GetElement(i) || std::abs(a->GetFractionVector()[i] - b->GetFractionVector()[i]) > 1.e-9)
			return false;

	return true;
}


std::shared_ptr<IonStoppingPowerRatio::Table> IonStoppingPowerRatio::Tabulate(const G4ParticleDefinition* ion, const G4Material* material) const
{
	const G4ParticleDefinition* proton = G4Proton::Definition();
	G4double massRatio = ion->GetPDGMass() / proton->GetPDGMass();

	auto table = std::make_shared<Table>(kNumberOfEnergies);
	for (std::size_t i = 0; i < kNumberOfEnergies; i++) {
		G4double protonEnergy = kMinEnergy * std::exp(i * kLogStep);
		(*table)[i] = fEmCalculator->ComputeElectronicDEDX(protonEnergy * massRatio, ion, material)
					/ fEmCalculator->ComputeElectronicDEDX(protonEnergy, proton, material);
	}
	return table;
}


void IonStoppingPowerRatio::Prepare(const G4Track* aTrack)
{
	const G4ParticleDefinition* ion = aTrack->GetParticleDefinition();
	if (ion->GetAtomicNumber() <= 0 || ion == G4Proton::Definition())
		return;

	// All materials of the geometry. There can be new ones in a later run.
	const G4ProductionCutsTable* couples = G4ProductionCutsTable::GetProductionCutsTable();
	G4int species = GetSpecies(ion);
	std::size_t& numberOfCouples = fNumberOfCouples[species];
	if (numberOfCouples == couples->GetTableSize())
		return;
	numberOfCouples = couples->GetTableSize();

	std::vector<std::shared_ptr<Table>>& tables = fTables[species];
	tables.resize(G4Material::GetNumberOfMaterials());

	std::vector<const G4Material*> compositions;
	for (std::size_t i = 0; i < couples->GetTableSize(); i++) {
		const G4Material* material = couples->GetMaterialCutsCouple(G4int(i))->GetMaterial();
		std::shared_ptr<Table>& table = tables[material->GetIndex()];

		for (const G4Material* other : compositions)
			if (!table && HaveSameComposition(material, other))
				table = tables[other->GetIndex()];

		if (!table)
			table = Tabulate(ion, material);

		if (std::none_of(compositions.begin(), compositions.end(), [&](const G4Material* other) { return tables[other->GetIndex()] == table; }))
			compositions.push_back(material);
	}
}


G4double IonStoppingPowerRatio::GetRatio(G4double protonEnergy, const G4ParticleDefinition* ion, const G4Material* material) const
{
	const Table& table = *fTables.at(GetSpecies(ion)).at(material->GetIndex());

	G4double position = std::log(protonEnergy / kMinEnergy) / kLogStep;
	if (position <= 0.)
		return table.front();
	if (position >= kNumberOfEnergies - 1)
		return table.back();

	std::size_t i = std::size_t(position);
	return table[i] + (position - i) * (table[i+1] - table[i]);
}
