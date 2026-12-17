#pragma once

namespace particle_craft::substances {

struct LJType {
	float sigma;
	float eps;
	// Schema v3 bond chemistry (zero when the atom carries no bond{} block;
	// aggregate LJType{sigma, eps} keeps working via the defaults).
	bool has_bond = false;
	float eps_B = 0.0f;        // absolute Morse depth
	float alpha_bar = 0.0f;    // dimensionless channel width ᾱ = α·σ
};

struct MoleculeLJ {
	int ljType;
	float relativePosX;
	float relativePosY;
};

struct MoleculeLJs {
	int count;
	MoleculeLJ* moleculeLj;
};

struct MoleculeType {
	MoleculeLJs ljPotentials;
	float mass;
	float momentOfInertia;
	float chemicalEnergy;   // formation energy (meter stock chemistry; default 0)
	// Schema v3: participation + per-molecule heat capacity + the absolute
	// melt window (meltTLo/meltTHi are 0 for non-bondable molecules — never
	// read: bondable=false means liq ≡ 1 by the saturating bounds encoding).
	bool bondable = false;
	float heatCapacity = 0.0f;
	float meltTLo = 0.0f;
	float meltTHi = 0.0f;
	// (ruptureK / ruptureP0 died with the thermal channel — schema Б′.)
};

}
