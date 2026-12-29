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

#ifndef IonStoppingPowerRatio_hh
#define IonStoppingPowerRatio_hh

#include "globals.hh"

#include <map>
#include <memory>
#include <vector>

class G4EmCalculator;
class G4Material;
class G4ParticleDefinition;
class G4Track;

// Electronic stopping power of an ion, divided by that of a proton of the same speed.
//
// G4EmCalculator works on the same objects as the transport. For an ion, it changes the mass and the charge in the
// ionisation process, and that changes the rest of the track. Between two tracks this does no harm, because Geant4 sets
// both at the start of each track. The ratios are therefore tabulated at that moment, when an ion species first appears.
class IonStoppingPowerRatio
{
public:
	IonStoppingPowerRatio();
	~IonStoppingPowerRatio();

	// To be called at the beginning of every track, from UserHookForBeginOfTrack()
	void Prepare(const G4Track* aTrack);

	// protonEnergy: kinetic energy of the proton of the same speed
	G4double GetRatio(G4double protonEnergy, const G4ParticleDefinition* ion, const G4Material* material) const;

private:
	typedef std::vector<G4double> Table;                        // ratio at fixed steps in log(protonEnergy)

	static G4int GetSpecies(const G4ParticleDefinition* ion);
	static G4bool HaveSameComposition(const G4Material* a, const G4Material* b);
	std::shared_ptr<Table> Tabulate(const G4ParticleDefinition* ion, const G4Material* material) const;

	G4EmCalculator* fEmCalculator;
	std::map<G4int, std::vector<std::shared_ptr<Table>>> fTables;   // species, then index of the material
	std::map<G4int, std::size_t> fNumberOfCouples;                  // when the tables of a species were made
};
#endif
