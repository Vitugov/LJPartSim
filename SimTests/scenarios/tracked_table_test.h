#pragma once

// Tracked-table tripwire (design §10, step-4 scope — registry-free):
// (a) addressing + cross-domain migration: a stamped molecule is addressed by
//     its table entry after EVERY update (deref position is continuous, the
//     tracked_id column round-trips), including across domain migrations;
// (b) loss: despawning the molecule leaves its entry STALE (epoch < anchor);
// (c) dormancy/resurrection: paging the domain out leaves the entry stale
//     while anchors advance; paging back in re-stamps it FRESH from the
//     persisted tracked_id column (zero special code).
// The mech-dependent scenarios (eaten-between-preps, second-layer anchors,
// paging-vs-verdict timing, disk ghost/tombstone) extend this test in step 5.
int RunTrackedTableSmoke();
