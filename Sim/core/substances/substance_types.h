#pragma once

#include <optional>
#include <string>
#include <vector>

namespace particle_craft::substances {

// Bond chemistry of the site WHEN bonding (schema v3, bond_physics_spec §1.1).
// Optional on the atom; MANDATORY on every site atom of a bondable molecule
// (the cross-validator enforces it). An unused bond{} block is legal and
// silent — atom types are shareable between bondable and non-bondable
// molecules.
struct AtomBondDef {
	float eps_B;       // ABSOLUTE Morse depth, energy units
	float alpha_bar;   // dimensionless channel width ᾱ = α·σ
};

struct AtomDef {
	std::string name;
	float mass;        // schema v2: mass lives on the atom (molecule mass = Σ site atom masses)
	float sigma;
	float epsilon;
	std::string color;
	float size;
	std::optional<AtomBondDef> bond;   // schema v3
};

struct MoleculeSiteDef {
	int atom_index;
	float relative_pos_x;
	float relative_pos_y;
};

// Charge site (schema v2, optional). Parsed/validated/persisted here; the GPU
// consumption (charge lookups + pair kernel) is F12.
struct ChargeSiteDef {
	float q;
	float x;
	float y;
};

// Absolute melt window (schema v3): temperatures in engine units, kB = 1.
// liq = 0 at T_lo (frozen floor), liq = 1 at T_hi (melt top). Present iff
// the molecule is bondable (the no-defaults policy §1.2).
struct MeltWindowDef {
	float t_lo;
	float t_hi;
};

// (The v4 thermal-rupture law RuptureLawDef {K, P0} died with the channel —
// schema Б′, docs/bond_blend_latch_plan.md §5: the geometric 2.5σ cut is the only
// reaper and needs no catalog law.)

struct MoleculeDef {
	std::string name;
	// MoI convention (F10 D6): absent = auto-computed Σ mᵢ·rᵢ² from atom masses;
	// 0 = rotation disabled; > 0 = explicit override.
	std::optional<float> moment_of_inertia;
	// Chemical (formation) energy of the type (meter stock-chemistry model,
	// owner 2026-07-15): optional, default 0 — old catalogs stay valid. The
	// reaction validator enforces per-rule consistency of deltaE against the
	// declared values; the energymeter books Σ E_form(type) as a stock column.
	float chemical_energy = 0.0f;
	// Schema v3 (no defaults — both fields are REQUIRED in the document;
	// the in-memory zero-init here is never observable past validation).
	bool bondable = false;             // participation switch (molecule-level)
	float c = 0.0f;                    // buffer heat capacity, [0.01, 100]
	std::optional<MeltWindowDef> melt_window;   // present iff bondable
	std::string color;
	float size;
	std::vector<MoleculeSiteDef> sites;
	std::vector<ChargeSiteDef> charges;
};

}
