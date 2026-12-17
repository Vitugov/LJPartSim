#pragma once

// `SimTests.exe substances` — directed test matrix for the F10 substances API:
// one minimal bad catalog per §6.2 violation class (assert the exact code
// appears in the SimAPI_ValidateSubstances report), the NAKED_CHARGE warning
// path (valid stays true), a positive round-trip (Set -> Initialize ->
// GetSubstancesJson == canonical input), and derived-value sanity (hand-
// computed mass/autoMoI; report spacing == SimAPI_GetMoleculeSpacing).
// Lives in its own .cpp: the report assertions parse JSON with nlohmann,
// which is ClCompile-only (not available to nvcc TUs).
int RunSubstancesTest();

// `SimTests.exe f10accept [soakSecs=60] [updatesCap=0]` — F10 §9.2/§9.3
// acceptance: user shapes (16-site ring, 6-site star, 1-site heavy grain)
// composed onto the base catalog client-style (one merged document), then per
// shape the timed recreate loop (Shutdown -> SetSubstances -> Initialize ->
// spawn 50k; budget <= 3 s) and a soak. updatesCap > 0 replaces the timed
// soak with a bounded make_step loop (for compute-sanitizer runs).
int RunF10Acceptance(int soak_seconds, int updates_cap);
