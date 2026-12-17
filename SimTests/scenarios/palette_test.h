#pragma once

// `SimTests.exe palette` — the type-palette gates (docs/type_palette_plan.md
// steps 2/5). Every leg dumps LMOL + LPAL after a few updates and checks the
// per-domain palette against a host mirror of the catalog JSON:
//   structure — palettes sorted ascending, the site CSR equals the catalog's
//     rows (rel_pos bits, LJ ids through the LJ palette), scalars / potentials
//     byte-equal, SELF window refs == the domain's molecule count;
//   mapping   — win_mol_pal[i] is the slot of the molecule's GLOBAL type
//     (through the neighbour's LMOL block) or PAL_NONE iff the type was not
//     admitted; rejected_molecules == the PAL_NONE count;
//   finite    — no NaN/Inf in positions / velocities after the run.
// Legs:
//   catalog  — substances.json, Water fill + five spawned islands (coverage
//              >= 5 types / >= 4 per window), determinism x2 (LPAL + LMOL);
//   many     — a GENERATED catalog of 1200 substances / 1500 atoms, 256
//              distinct types spawned into the zone (<= 255 per window), 60
//              updates, no overflow, determinism x2;
//   overflow — 320 single-site types in one 63 A patch: OVERFLOW_MOL on the
//              home domain (present > 255, admitted == 255), the plan's skip
//              policy (rejected molecules carry PAL_NONE, drift, no NaN),
//              determinism x2;
//   overlj   — 200 two-site types over 400 distinct atoms in one patch:
//              OVERFLOW_LJ (the LJ-palette cut of the admitted prefix).
// Exit 0 = all pass.
// leg_filter: nullptr/"" = every leg, else one of catalog|many|overflow|overlj;
// updates_override > 0 replaces the leg's update count (bisection aid).
int RunPaletteTest(const char* leg_filter, int updates_override);
