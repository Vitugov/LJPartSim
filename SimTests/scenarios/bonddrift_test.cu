// ============================================================================
// bonddrift_test.cu — NVE drift of a spawned bond solid vs stiffness budget
// (owner order 2026-07-29; design discussion in the session log).
//
// The question: the validator's frozen-oscillator plank
//   (57 + 2*alpha_bar^2) * eps_B * dt^2 / (mu * sigma^2) <= 0.04
// was calibrated on a PAIR; a hex lattice (z = 6) carries collective modes
// above the pair frequency, and the owner has SEEN substantial drift at
// eps_B > 1000 — on light atoms, where 1000 IS the plank. The steel catalog
// (m 12 / sigma 3) reaches the same plank only at eps_B ~ 16744. This stand
// walks the eps_B ladder at fixed mass and reports the closed NVE drift of a
// standing body, so the working point for the engine (2000..10000) gets a
// measured number instead of a fear.
//
// Rig per leg (the ksweep discipline, bondheat_test.cu, but the body is
// SPAWNED through the solid-authoring S2 API, not a worldgen fill):
//   1. own one-atom catalog (eps_B, mass, eps_M, c scaled per leg);
//   2. empty world, bond ON / formation OFF / exchange ON (beta 0.5),
//      gravity 0 — nothing host-gated runs, sources ≡ 0;
//   3. spawn a COLS x ROWS hex patch as ONE atomic autoBonds batch, each
//      molecule kicked with speed V0 in a hash-random direction (COM drift
//      subtracted) — the thermal excitation of the working wall;
//   4. settle SETTLE updates (kick equipartitions KE <-> U <-> e_buf);
//   5. meter a fixed METERED-update NVE span (stride 10);
//   6. report: closed drift Delta(E_total) - Delta(sources) over the span,
//      per-update rate, 10-segment rate band (linearity check for the
//      owner's linear extrapolation), T_buf start/end, bond-half census
//      before/after (a rupture would contaminate the reading — loud, not
//      folded in), shortfall tripwire.
//
// The m=1 control leg scales eps_B, eps_M and c by 1/12 at the same
// velocities: the equations of motion are INVARIANT under (eps, m) -> (eps,
// m)/12 (a = F/m), so the FRACTIONAL drift must match the m=12 twin if the
// drift is physical — and must NOT match if a fixed-point floor (accel
// encode quanta, lj_pos_t grid, e_buf 2^-7) dominates: those do not scale.
// ============================================================================

#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <string>
#include <vector>
#include <cuda_runtime.h>

#include "orchestration/api/sim_api.h"
#include "data_set/structures/base_types_declaration.h"
#include "shared_structures.h"
#include "harness.h"
#include "common/worldgen_json.h"
#include "common/scenario_utils.h"
#include "common/dump_formats.h"
#include "common/bond_dump.h"
#include "common/meter_file.h"
#include "scenarios/bonddrift_test.h"

using namespace particle_craft::core::shared;

namespace bonddrift_test {

// ---- the ladder -------------------------------------------------------------

// Steel material base (owner's engine catalog 2026-07-29).
constexpr double BASE_MASS  = 12.0;
constexpr double BASE_SIGMA = 3.0;
constexpr double BASE_EPS_M = 40.0;
constexpr double BASE_C     = 10.0;
constexpr double ALPHA_BAR  = 6.0;
constexpr double T_LO       = 1000.0;
constexpr double T_HI       = 1500.0;

// Body: a COLS x ROWS triangular-lattice patch centred in the skin-free
// rectangle of the 3x3 zone anchored at (-1,-1) (engine_test lesson
// 2026-07-28: every open edge pins FROZEN_SKIN_CHUNKS = 3 chunks = 37.5 A,
// so the skin-free rect is [-37.5, 112.5]^2 and the body must be centred
// INSIDE it — one skin-touching molecule cancels the whole atomic batch).
constexpr int    COLS = 24;
constexpr int    ROWS = 24;
constexpr double CX   = 37.5;
constexpr double CY   = 37.5;

constexpr int SETTLE      = 300;    // equipartition before the metered span
constexpr int METER_STRIDE = 10;
constexpr unsigned KICK_SEED = 0xD21Fu;

struct Leg {
	const char* tag;
	double eps_b;
	double mass_scale;   // 1.0 = steel; 1/12 = the full-scaling control
	double v0;           // excitation speed per molecule
	double sigma;        // atom sigma (lattice step follows: a = 2^(1/6)*sigma)
	double abar;         // alpha_bar (the stretch knob; 6.0 = the ladder base)
	double beta;         // exchange beta; 0.5 = the stand default. The floor
	                     // discriminator (owner 2026-08-01) runs 0.001: a
	                     // bond world cannot run energy OFF (init invariant
	                     // bond.enabled => energy.enabled), so the probe
	                     // shrinks the transactions ~x500 instead.
	int cols = COLS;     // body size; 16x16 = the SINGLE-DOMAIN probe «г»
	int rows = ROWS;     // (no window seams: neighbor windows' int16 grids
	                     // are offset by 0.4 quanta — 75 = 42278.4 quanta)
	int sync = 1;        // exchange sync frame (SimAPI_DebugSetExchangeSyncFrame);
	                     // 0 = the stale-sync discriminator (owner 2026-08-01)
	int snap = 0;        // 1 = snap sigma to the int8 ScalarFP node (owner
	                     // 2026-08-05): sigma := 2*sigma_half_t(sigma/2) —
	                     // the force r_e equals the spawn lattice EXACTLY,
	                     // the sigma-tension seed is zero by construction
	                     // (the sig449 accident made deliberate).
	int seed_off = 0;    // kick-direction seed replica (owner 2026-08-05):
	                     // separates real β-signal from single-trajectory
	                     // variance of the ledger slope.
};

// eps_B points chosen on the BUDGET axis: 0.0011 (today's 480), 0.0048,
// 0.0100 (the "<1%" mark), 0.0239, 0.0399 (just under the 0.04 plank;
// 16744 lands ON it and float rounding may reject). Two excitations:
// cold jiggle and a hot working wall. Controls: the m=1 leg scales the top
// point /12 by MASS; the sig449 leg reaches the SAME budget through SIGMA
// (eps_B x (4.488/3)^2, just under SIGMA_MAX 4.4888) — theory says the pump
// tracks the budget either way (curvature k ~ eps_B/sigma^2 is fixed);
// this leg is the empirical cell for the sigma direction.
constexpr double SIGMA_BIG = 4.488;
// The DIAGONAL legs (package 2-minimal, 2026-08-01): the stretch law
// eps_B*abar^2 = const keeps the budget — abar 6 -> 2.5 (the new
// ALPHA_BAR_MIN after the taper window moved to [2.1s, 2.5s]) with
// eps_B x (6/2.5)^2 = x5.76 must land on the SAME drift as its abar=6
// twin if the budget is the one variable (F_max meanwhile grows x2.4).
constexpr double AB_DIAG = 2.5;
constexpr double DIAG_SCALE = (ALPHA_BAR / AB_DIAG) * (ALPHA_BAR / AB_DIAG);
static const Leg LEGS[] = {
	{ "eb480_cold",   480.0,           1.0,        2.0, BASE_SIGMA, ALPHA_BAR, 0.5 },
	{ "eb2000_cold",  2000.0,          1.0,        2.0, BASE_SIGMA, ALPHA_BAR, 0.5 },
	{ "eb4186_cold",  4186.0,          1.0,        2.0, BASE_SIGMA, ALPHA_BAR, 0.5 },
	{ "eb10000_cold", 10000.0,         1.0,        2.0, BASE_SIGMA, ALPHA_BAR, 0.5 },
	{ "eb16700_cold", 16700.0,         1.0,        2.0, BASE_SIGMA, ALPHA_BAR, 0.5 },
	{ "eb480_hot",    480.0,           1.0,        8.0, BASE_SIGMA, ALPHA_BAR, 0.5 },
	{ "eb2000_hot",   2000.0,          1.0,        8.0, BASE_SIGMA, ALPHA_BAR, 0.5 },
	{ "eb4186_hot",   4186.0,          1.0,        8.0, BASE_SIGMA, ALPHA_BAR, 0.5 },
	{ "eb10000_hot",  10000.0,         1.0,        8.0, BASE_SIGMA, ALPHA_BAR, 0.5 },
	{ "eb16700_hot",  16700.0,         1.0,        8.0, BASE_SIGMA, ALPHA_BAR, 0.5 },
	{ "ctrl_m1_cold", 16700.0 / 12.0,  1.0 / 12.0, 2.0, BASE_SIGMA, ALPHA_BAR, 0.5 },
	{ "ctrl_m1_hot",  16700.0 / 12.0,  1.0 / 12.0, 8.0, BASE_SIGMA, ALPHA_BAR, 0.5 },
	{ "sig449_cold",  16700.0 * (SIGMA_BIG / BASE_SIGMA) * (SIGMA_BIG / BASE_SIGMA),
	                                   1.0,        2.0, SIGMA_BIG,  ALPHA_BAR, 0.5 },
	{ "sig449_hot",   16700.0 * (SIGMA_BIG / BASE_SIGMA) * (SIGMA_BIG / BASE_SIGMA),
	                                   1.0,        8.0, SIGMA_BIG,  ALPHA_BAR, 0.5 },
	{ "diag2k_cold",  2000.0 * DIAG_SCALE,  1.0,  2.0, BASE_SIGMA, AB_DIAG, 0.5 },
	{ "diag2k_hot",   2000.0 * DIAG_SCALE,  1.0,  8.0, BASE_SIGMA, AB_DIAG, 0.5 },
	{ "diag16k_cold", 16700.0 * DIAG_SCALE, 1.0,  2.0, BASE_SIGMA, AB_DIAG, 0.5 },
	{ "diag16k_hot",  16700.0 * DIAG_SCALE, 1.0,  8.0, BASE_SIGMA, AB_DIAG, 0.5 },
	// The ridge-zone legs (owner 2026-08-01, floor lowered to 1.0): the
	// same eb2000 budget continued down the eps*abar^2 = const diagonal
	// into taper-ridge-dominated territory. NOTE a standing body never
	// samples the ridge (bonded pairs live at r_e) — these legs measure the
	// WIDE-WELL BOTTOM drift; the ridge matters for rupture stands.
	{ "a15_cold",     2000.0 * 16.0,        1.0,  2.0, BASE_SIGMA, 1.5, 0.5 },
	{ "a15_hot",      2000.0 * 16.0,        1.0,  8.0, BASE_SIGMA, 1.5, 0.5 },
	{ "a10_cold",     2000.0 * 36.0,        1.0,  2.0, BASE_SIGMA, 1.0, 0.5 },
	{ "a10_hot",      2000.0 * 36.0,        1.0,  8.0, BASE_SIGMA, 1.0, 0.5 },
	// The v0 = 0 floor legs (owner 2026-08-01): a spawned lattice at EXACT
	// float r_e with zero kick. The only excitation left is the machinery
	// itself (window positions are int16-quantized, q ≈ 0.0018 — forces are
	// sampled off-grid while the integrator walks float). If the drift does
	// NOT vanish with the amplitudes, the grid/floor is convicted.
	// Finding 2026-08-01: the floor IS 86–98% of the cold drift, ∝ (εᾱ)².
	{ "v0_eb2000",    2000.0,               1.0,  0.0, BASE_SIGMA, ALPHA_BAR, 0.5 },
	{ "v0_eb16700",   16700.0,              1.0,  0.0, BASE_SIGMA, ALPHA_BAR, 0.5 },
	{ "v0_a10",       2000.0 * 36.0,        1.0,  0.0, BASE_SIGMA, 1.0, 0.5 },
	// The exchange discriminator (owner 2026-08-01, probe «а»): the same
	// three floor legs with beta 0.5 -> 0.001 — exchange transactions
	// shrink ~x500 (full OFF is impossible: bond.enabled requires
	// energy.enabled, init invariant). Floor collapses => the X1/X2
	// exchange is the pump; floor stays => the pump is in the
	// force/integration path.
	{ "x0_eb2000",    2000.0,               1.0,  0.0, BASE_SIGMA, ALPHA_BAR, 0.001 },
	{ "x0_eb16700",   16700.0,              1.0,  0.0, BASE_SIGMA, ALPHA_BAR, 0.001 },
	{ "x0_a10",       2000.0 * 36.0,        1.0,  0.0, BASE_SIGMA, 1.0, 0.001 },
	// The KICKED beta-discriminator (owner 2026-08-01, clean-physics hunt):
	// beta 0.001 twins of the live ladder rungs. The ladder collapses with
	// beta => the X1/X2 residual leak is the main remaining pump; survives
	// => the pump is in the integrator/update structure. The T-profile
	// confound is second-order: relative drift is already T-independent
	// (the cold/hot collapse of the clean ladder).
	{ "xk2k_cold",    2000.0,               1.0,  2.0, BASE_SIGMA, ALPHA_BAR, 0.001 },
	{ "xk16k_cold",   16700.0,              1.0,  2.0, BASE_SIGMA, ALPHA_BAR, 0.001 },
	{ "xk16k_hot",    16700.0,              1.0,  8.0, BASE_SIGMA, ALPHA_BAR, 0.001 },
	{ "xka10_cold",   2000.0 * 36.0,        1.0,  2.0, BASE_SIGMA, 1.0, 0.001 },
	// The sync-OFF discriminator (owner 2026-08-01, X1/X2 hunt step 1): the
	// stale-sync hypothesis (exchange_phase.cuh:192 — accelerations «stale
	// by one substep, an O(dt²) residual») predicts that WITHOUT the sync
	// frame the bare mixed-time correlation takes over — on betascan it
	// pumped NEGATIVE (−202%/hour at β=0.5, ×390 the sync residual).
	{ "so2k_cold",    2000.0,               1.0,  2.0, BASE_SIGMA, ALPHA_BAR, 0.5, 24, 24, 0 },
	{ "so16k_cold",   16700.0,              1.0,  2.0, BASE_SIGMA, ALPHA_BAR, 0.5, 24, 24, 0 },
	{ "so16k_hot",    16700.0,              1.0,  8.0, BASE_SIGMA, ALPHA_BAR, 0.5, 24, 24, 0 },
	// The β-curve on eb16700_cold (0.001 = xk16k_cold and 0.5 = eb16700_cold
	// already exist): four midpoints nail the β-order of the residual.
	{ "bc01_16k",     16700.0,              1.0,  2.0, BASE_SIGMA, ALPHA_BAR, 0.01, 24, 24, 1 },
	{ "bc05_16k",     16700.0,              1.0,  2.0, BASE_SIGMA, ALPHA_BAR, 0.05, 24, 24, 1 },
	{ "bc10_16k",     16700.0,              1.0,  2.0, BASE_SIGMA, ALPHA_BAR, 0.10, 24, 24, 1 },
	{ "bc25_16k",     16700.0,              1.0,  2.0, BASE_SIGMA, ALPHA_BAR, 0.25, 24, 24, 1 },
	// SNAPPED-SIGMA legs (owner 2026-08-05): sigma on the int8 node — the
	// sigma-tension seed is zero. Prediction of the transient hypothesis:
	// the v0 floors collapse to sig449-class noise, and the kicked deep-
	// stretch leg sheds its transient share.
	{ "vq_2k",        2000.0,               1.0,  0.0, BASE_SIGMA, ALPHA_BAR, 0.5, 24, 24, 1, 1 },
	{ "vq_16k",       16700.0,              1.0,  0.0, BASE_SIGMA, ALPHA_BAR, 0.5, 24, 24, 1, 1 },
	{ "vq_a10",       2000.0 * 36.0,        1.0,  0.0, BASE_SIGMA, 1.0, 0.5, 24, 24, 1, 1 },
	{ "kq_a10_cold",  2000.0 * 36.0,        1.0,  2.0, BASE_SIGMA, 1.0, 0.5, 24, 24, 1, 1 },
	{ "kq_16k_cold",  16700.0,              1.0,  2.0, BASE_SIGMA, ALPHA_BAR, 0.5, 24, 24, 1, 1 },
	// Seed replicas (owner 2026-08-05): the ledger slope of ONE trajectory
	// has variance; three seeds per key β-point separate the real exchange
	// signal in the post-rotation β-curve from single-run noise.
	{ "r2_16k_b50",   16700.0,              1.0,  2.0, BASE_SIGMA, ALPHA_BAR, 0.5, 24, 24, 1, 0, 1 },
	{ "r3_16k_b50",   16700.0,              1.0,  2.0, BASE_SIGMA, ALPHA_BAR, 0.5, 24, 24, 1, 0, 2 },
	{ "r2_16k_b10",   16700.0,              1.0,  2.0, BASE_SIGMA, ALPHA_BAR, 0.10, 24, 24, 1, 0, 1 },
	{ "r3_16k_b10",   16700.0,              1.0,  2.0, BASE_SIGMA, ALPHA_BAR, 0.10, 24, 24, 1, 0, 2 },
	{ "r2_16k_b001",  16700.0,              1.0,  2.0, BASE_SIGMA, ALPHA_BAR, 0.001, 24, 24, 1, 0, 1 },
	{ "r3_16k_b001",  16700.0,              1.0,  2.0, BASE_SIGMA, ALPHA_BAR, 0.001, 24, 24, 1, 0, 2 },
	{ "r2_16k_b01",   16700.0,              1.0,  2.0, BASE_SIGMA, ALPHA_BAR, 0.01, 24, 24, 1, 0, 1 },
	{ "r3_16k_b01",   16700.0,              1.0,  2.0, BASE_SIGMA, ALPHA_BAR, 0.01, 24, 24, 1, 0, 2 },
	// Deep-stretch replicas (owner 2026-08-05): the only residents above the
	// instrument noise — seed spread at the long window separates real
	// anharmonic drift from trajectory variance.
	{ "r2_a10c",      2000.0 * 36.0,        1.0,  2.0, BASE_SIGMA, 1.0, 0.5, 24, 24, 1, 0, 1 },
	{ "r3_a10c",      2000.0 * 36.0,        1.0,  2.0, BASE_SIGMA, 1.0, 0.5, 24, 24, 1, 0, 2 },
	{ "r2_d16k",      16700.0 * DIAG_SCALE, 1.0,  2.0, BASE_SIGMA, AB_DIAG, 0.5, 24, 24, 1, 0, 1 },
	{ "r3_d16k",      16700.0 * DIAG_SCALE, 1.0,  2.0, BASE_SIGMA, AB_DIAG, 0.5, 24, 24, 1, 0, 2 },
	// The ε-vs-ᾱ SEPARATION matrix (owner 2026-08-05: «дело не в низкой ᾱ,
	// а в высоком ε» — the diagonal confounded them). Fixed ε, ᾱ sweep,
	// two seeds each; ε=72000 at ᾱ=6 is over the validator plank (0.096).
	{ "ea4_16k",      16700.0,              1.0,  2.0, BASE_SIGMA, 4.0, 0.5, 24, 24, 1, 0, 0 },
	{ "ea4_16k_s2",   16700.0,              1.0,  2.0, BASE_SIGMA, 4.0, 0.5, 24, 24, 1, 0, 1 },
	{ "ea25_16k",     16700.0,              1.0,  2.0, BASE_SIGMA, 2.5, 0.5, 24, 24, 1, 0, 0 },
	{ "ea25_16k_s2",  16700.0,              1.0,  2.0, BASE_SIGMA, 2.5, 0.5, 24, 24, 1, 0, 1 },
	{ "ea15_16k",     16700.0,              1.0,  2.0, BASE_SIGMA, 1.5, 0.5, 24, 24, 1, 0, 0 },
	{ "ea15_16k_s2",  16700.0,              1.0,  2.0, BASE_SIGMA, 1.5, 0.5, 24, 24, 1, 0, 1 },
	{ "ea25_72k",     2000.0 * 36.0,        1.0,  2.0, BASE_SIGMA, 2.5, 0.5, 24, 24, 1, 0, 0 },
	{ "ea25_72k_s2",  2000.0 * 36.0,        1.0,  2.0, BASE_SIGMA, 2.5, 0.5, 24, 24, 1, 0, 1 },
	// β=0.05 U-minimum confirmation replicas (owner: «β 0.05 явно
	// выигрывает» — n=1 so far).
	{ "r2_bc05",      16700.0,              1.0,  2.0, BASE_SIGMA, ALPHA_BAR, 0.05, 24, 24, 1, 0, 1 },
	{ "r3_bc05",      16700.0,              1.0,  2.0, BASE_SIGMA, ALPHA_BAR, 0.05, 24, 24, 1, 0, 2 },
	// Probe «г» (owner 2026-08-01): the same floor legs on a 16x16 body
	// fully inside ONE domain (52x44 units centred at 37.5) — zero
	// cross-window pairs. Compare per-BOND rates vs the 24x24 twins:
	// collapse => the window-seam asymmetry is the pump.
	// VERDICT: seams acquitted — per-bond rates identical ±9%.
	{ "d1_eb2000",    2000.0,               1.0,  0.0, BASE_SIGMA, ALPHA_BAR, 0.5, 16, 16 },
	{ "d1_eb16700",   16700.0,              1.0,  0.0, BASE_SIGMA, ALPHA_BAR, 0.5, 16, 16 },
	{ "d1_a10",       2000.0 * 36.0,        1.0,  0.0, BASE_SIGMA, 1.0, 0.5, 16, 16 },
	// KICKED single-domain twins (2026-08-05, the seam-asymmetry hunt): the
	// v0=0 probe «г» acquitted seams for the STATIONARY floor only — that
	// floor was 86–98% sigma-tension and buried any seam signal. The kicked
	// ceiling was never measured seam-free. Mechanism under test: the force
	// kernel stages neighbor positions PER WINDOW FRAME (offset_position adds
	// ±75 with float rounding), so a seam-crossing pair sees two different
	// dx roundings — action != reaction, asymmetry ∝ bond curvature. A
	// 16x16 body fully inside ONE domain has ZERO cross-window pairs: if the
	// kicked eps-ceiling collapses to per-bond floor here, seams are the pump.
	{ "k1d_a10",      2000.0 * 36.0,        1.0,  2.0, BASE_SIGMA, 1.0, 0.5, 16, 16 },
	{ "k1d_a10_s2",   2000.0 * 36.0,        1.0,  2.0, BASE_SIGMA, 1.0, 0.5, 16, 16, 1, 0, 1 },
	{ "k1d_d16k",     16700.0 * DIAG_SCALE, 1.0,  2.0, BASE_SIGMA, AB_DIAG, 0.5, 16, 16 },
	{ "k1d_d16k_s2",  16700.0 * DIAG_SCALE, 1.0,  2.0, BASE_SIGMA, AB_DIAG, 0.5, 16, 16, 1, 0, 1 },
	{ "k1d_16k",      16700.0,              1.0,  2.0, BASE_SIGMA, ALPHA_BAR, 0.5, 16, 16 },
	{ "k1d_16k_s2",   16700.0,              1.0,  2.0, BASE_SIGMA, ALPHA_BAR, 0.5, 16, 16, 1, 0, 1 },
	// beta = 0.05 (the U-minimum) at the eps = 72k ceiling: does the floor
	// tuning also scale the ceiling, or are the two pumps independent?
	{ "ba05_a10",     2000.0 * 36.0,        1.0,  2.0, BASE_SIGMA, 1.0, 0.05 },
	{ "ba05_a10_s2",  2000.0 * 36.0,        1.0,  2.0, BASE_SIGMA, 1.0, 0.05, 24, 24, 1, 0, 1 },
	// KICKED bisection (2026-08-05): the v0=0 bisection found the STATIONARY
	// pump's minimal system (3x1) — the kicked ceiling pump was never
	// bisected. d16k class (the strongest per-bond signal, 2.7e-4 u/upd/bond
	// at 24x24). Scaling with size separates per-bond vs collective; the
	// smallest pumping system becomes the step-dump dissection target.
	{ "kb2x1_d16k",   16700.0 * DIAG_SCALE, 1.0,  2.0, BASE_SIGMA, AB_DIAG, 0.5, 2, 1 },
	{ "kb3x1_d16k",   16700.0 * DIAG_SCALE, 1.0,  2.0, BASE_SIGMA, AB_DIAG, 0.5, 3, 1 },
	{ "kb2x2_d16k",   16700.0 * DIAG_SCALE, 1.0,  2.0, BASE_SIGMA, AB_DIAG, 0.5, 2, 2 },
	{ "kb3x3_d16k",   16700.0 * DIAG_SCALE, 1.0,  2.0, BASE_SIGMA, AB_DIAG, 0.5, 3, 3 },
	{ "kb5x5_d16k",   16700.0 * DIAG_SCALE, 1.0,  2.0, BASE_SIGMA, AB_DIAG, 0.5, 5, 5 },
	{ "kb8x8_d16k",   16700.0 * DIAG_SCALE, 1.0,  2.0, BASE_SIGMA, AB_DIAG, 0.5, 8, 8 },
	{ "kb8x8_d16k_s2", 16700.0 * DIAG_SCALE, 1.0, 2.0, BASE_SIGMA, AB_DIAG, 0.5, 8, 8, 1, 0, 1 },
	{ "kb12x12_d16k", 16700.0 * DIAG_SCALE, 1.0,  2.0, BASE_SIGMA, AB_DIAG, 0.5, 12, 12 },
	// The kicked PAIR pumps x370 per bond (kb2x1 +981 u = x20 its own kick,
	// 2026-08-05) — the whole mystery reduced to a two-body system. The
	// beta-ladder on it + the TRUE-ZERO beta legs: beta = 0 makes dk_full
	// == 0 identically (X1 fires nothing) — the discriminator beta = 0.001
	// could not be for KICKED systems (K_n spikes still cross the e_int
	// quantum at 0.001: xka10 moved +5020 u of e_buf). If the pair AND the
	// lattice die at beta = 0, the ONE pump = exchange x leapfrog interplay.
	{ "kp_b0",        16700.0 * DIAG_SCALE, 1.0,  2.0, BASE_SIGMA, AB_DIAG, 0.0, 2, 1 },
	{ "kp_b001",      16700.0 * DIAG_SCALE, 1.0,  2.0, BASE_SIGMA, AB_DIAG, 0.001, 2, 1 },
	{ "kp_b05",       16700.0 * DIAG_SCALE, 1.0,  2.0, BASE_SIGMA, AB_DIAG, 0.05, 2, 1 },
	{ "kp_b50_s2",    16700.0 * DIAG_SCALE, 1.0,  2.0, BASE_SIGMA, AB_DIAG, 0.5, 2, 1, 1, 0, 1 },
	// HONEST beta = 0 (owner 2026-08-05, variant A): the validator now admits
	// [0, 1] and the WSM launch gate reads beta > 0 — at 0 the X1/X2 kernels
	// NEVER launch (influence exactly zero). The _z (1e-4) twins stay as the
	// cross-check: threshold-starved vs truly-off must agree to seed noise.
	{ "kp_b0",        16700.0 * DIAG_SCALE, 1.0,  2.0, BASE_SIGMA, AB_DIAG, 0.0, 2, 1 },
	{ "kl_a10_b0",    2000.0 * 36.0,        1.0,  2.0, BASE_SIGMA, 1.0, 0.0 },
	{ "kl_a10_b0_s2", 2000.0 * 36.0,        1.0,  2.0, BASE_SIGMA, 1.0, 0.0, 24, 24, 1, 0, 1 },
	{ "kl_d16k_b0",   16700.0 * DIAG_SCALE, 1.0,  2.0, BASE_SIGMA, AB_DIAG, 0.0 },
	{ "kl_16k_b0",    16700.0,              1.0,  2.0, BASE_SIGMA, ALPHA_BAR, 0.0 },
	// The β=0 point of the FLOOR curve (owner 2026-08-05: focus on ε=16.7k,
	// forget the high-ε ceiling for now): seed replicas per the instrument
	// passport (claims below ±50 need window 10000 AND ≥2 seeds).
	{ "kl_16k_b0_s2", 16700.0,              1.0,  2.0, BASE_SIGMA, ALPHA_BAR, 0.0, 24, 24, 1, 0, 1 },
	{ "kl_16k_b0_s3", 16700.0,              1.0,  2.0, BASE_SIGMA, ALPHA_BAR, 0.0, 24, 24, 1, 0, 2 },
	// T-CONTROL of the left shoulder (owner 2026-08-05): measured window
	// kinetics at v0=2 — β=0: K≈8305 u (self-heating 6600→8600); β=0.5:
	// K≈2548 (stationary). The confound-free comparison:
	//   tc0_v11 — β=0 at v0 = 2·sqrt(2548/8305) = 1.108 → K matches the
	//             β=0.5 twin; drift ≈ basin (~20) ⇒ the shoulder was pure
	//             temperature; drift ≈ 76 ⇒ the exchange damps machinery.
	//   tc5_v36 — the mirror: β=0.5 at v0 = 3.61 → K matches β=0 at v0=2.
	//   tc0_v10/v15 — the drift(K) law at β=0 (interpolation anchors).
	{ "tc0_v11",      16700.0,              1.0,  1.108, BASE_SIGMA, ALPHA_BAR, 0.0 },
	{ "tc0_v11_s2",   16700.0,              1.0,  1.108, BASE_SIGMA, ALPHA_BAR, 0.0, 24, 24, 1, 0, 1 },
	{ "tc0_v11_s3",   16700.0,              1.0,  1.108, BASE_SIGMA, ALPHA_BAR, 0.0, 24, 24, 1, 0, 2 },
	{ "tc5_v36",      16700.0,              1.0,  3.61, BASE_SIGMA, ALPHA_BAR, 0.5 },
	{ "tc5_v36_s2",   16700.0,              1.0,  3.61, BASE_SIGMA, ALPHA_BAR, 0.5, 24, 24, 1, 0, 1 },
	{ "tc5_v36_s3",   16700.0,              1.0,  3.61, BASE_SIGMA, ALPHA_BAR, 0.5, 24, 24, 1, 0, 2 },
	{ "tc0_v10",      16700.0,              1.0,  1.0, BASE_SIGMA, ALPHA_BAR, 0.0 },
	{ "tc0_v10_s2",   16700.0,              1.0,  1.0, BASE_SIGMA, ALPHA_BAR, 0.0, 24, 24, 1, 0, 1 },
	{ "tc0_v15",      16700.0,              1.0,  1.5, BASE_SIGMA, ALPHA_BAR, 0.0 },
	{ "tc0_v15_s2",   16700.0,              1.0,  1.5, BASE_SIGMA, ALPHA_BAR, 0.0, 24, 24, 1, 0, 1 },
	{ "bc005_16k",    16700.0,              1.0,  2.0, BASE_SIGMA, ALPHA_BAR, 0.005, 24, 24, 1, 0, 0 },
	{ "bc005_16k_s2", 16700.0,              1.0,  2.0, BASE_SIGMA, ALPHA_BAR, 0.005, 24, 24, 1, 0, 1 },
	{ "bc005_16k_s3", 16700.0,              1.0,  2.0, BASE_SIGMA, ALPHA_BAR, 0.005, 24, 24, 1, 0, 2 },
	// The surprise base point (−13±20 on the first triple — BELOW the old
	// U-basin): three more seeds to pin the true minimum.
	{ "bc005_16k_s4", 16700.0,              1.0,  2.0, BASE_SIGMA, ALPHA_BAR, 0.005, 24, 24, 1, 0, 3 },
	{ "bc005_16k_s5", 16700.0,              1.0,  2.0, BASE_SIGMA, ALPHA_BAR, 0.005, 24, 24, 1, 0, 4 },
	{ "bc005_16k_s6", 16700.0,              1.0,  2.0, BASE_SIGMA, ALPHA_BAR, 0.005, 24, 24, 1, 0, 5 },
	// THE ZERO-EXCHANGE ε LADDER (owner 2026-08-05, direction 2 opener):
	// pure machinery drift (β = 0, X1/X2 never launch) vs ε at IDENTICAL
	// everything else. ᾱ = 4 uniformly — the only ᾱ that fits the whole
	// 512..65536 ladder under the 0.04 stiffness plank (ᾱ = 6 trips it at
	// 32768: budget 0.0437). Powers of two per the owner's list.
	{ "ze512",        512.0,                1.0,  2.0, BASE_SIGMA, 4.0, 0.0 },
	{ "ze512_s2",     512.0,                1.0,  2.0, BASE_SIGMA, 4.0, 0.0, 24, 24, 1, 0, 1 },
	{ "ze512_s3",     512.0,                1.0,  2.0, BASE_SIGMA, 4.0, 0.0, 24, 24, 1, 0, 2 },
	{ "ze2k",         2048.0,               1.0,  2.0, BASE_SIGMA, 4.0, 0.0 },
	{ "ze2k_s2",      2048.0,               1.0,  2.0, BASE_SIGMA, 4.0, 0.0, 24, 24, 1, 0, 1 },
	{ "ze2k_s3",      2048.0,               1.0,  2.0, BASE_SIGMA, 4.0, 0.0, 24, 24, 1, 0, 2 },
	{ "ze4k",         4096.0,               1.0,  2.0, BASE_SIGMA, 4.0, 0.0 },
	{ "ze4k_s2",      4096.0,               1.0,  2.0, BASE_SIGMA, 4.0, 0.0, 24, 24, 1, 0, 1 },
	{ "ze4k_s3",      4096.0,               1.0,  2.0, BASE_SIGMA, 4.0, 0.0, 24, 24, 1, 0, 2 },
	{ "ze8k",         8192.0,               1.0,  2.0, BASE_SIGMA, 4.0, 0.0 },
	{ "ze8k_s2",      8192.0,               1.0,  2.0, BASE_SIGMA, 4.0, 0.0, 24, 24, 1, 0, 1 },
	{ "ze8k_s3",      8192.0,               1.0,  2.0, BASE_SIGMA, 4.0, 0.0, 24, 24, 1, 0, 2 },
	{ "ze16k",        16384.0,              1.0,  2.0, BASE_SIGMA, 4.0, 0.0 },
	{ "ze16k_s2",     16384.0,              1.0,  2.0, BASE_SIGMA, 4.0, 0.0, 24, 24, 1, 0, 1 },
	{ "ze16k_s3",     16384.0,              1.0,  2.0, BASE_SIGMA, 4.0, 0.0, 24, 24, 1, 0, 2 },
	{ "ze32k",        32768.0,              1.0,  2.0, BASE_SIGMA, 4.0, 0.0 },
	{ "ze32k_s2",     32768.0,              1.0,  2.0, BASE_SIGMA, 4.0, 0.0, 24, 24, 1, 0, 1 },
	{ "ze32k_s3",     32768.0,              1.0,  2.0, BASE_SIGMA, 4.0, 0.0, 24, 24, 1, 0, 2 },
	{ "ze64k",        65536.0,              1.0,  2.0, BASE_SIGMA, 4.0, 0.0 },
	{ "ze64k_s2",     65536.0,              1.0,  2.0, BASE_SIGMA, 4.0, 0.0, 24, 24, 1, 0, 1 },
	{ "ze64k_s3",     65536.0,              1.0,  2.0, BASE_SIGMA, 4.0, 0.0, 24, 24, 1, 0, 2 },
	// The SIGMA-MAX twin ladder (owner 2026-08-05): same ε powers, σ at the
	// catalog ceiling (4.488, just under SIGMA_MAX), ᾱ = 2.5 — the machinery
	// law's σ/ᾱ dependence at zero exchange.
	{ "zs512",        512.0,                1.0,  2.0, SIGMA_BIG, 2.5, 0.0 },
	{ "zs512_s2",     512.0,                1.0,  2.0, SIGMA_BIG, 2.5, 0.0, 24, 24, 1, 0, 1 },
	{ "zs512_s3",     512.0,                1.0,  2.0, SIGMA_BIG, 2.5, 0.0, 24, 24, 1, 0, 2 },
	{ "zs2k",         2048.0,               1.0,  2.0, SIGMA_BIG, 2.5, 0.0 },
	{ "zs2k_s2",      2048.0,               1.0,  2.0, SIGMA_BIG, 2.5, 0.0, 24, 24, 1, 0, 1 },
	{ "zs2k_s3",      2048.0,               1.0,  2.0, SIGMA_BIG, 2.5, 0.0, 24, 24, 1, 0, 2 },
	{ "zs4k",         4096.0,               1.0,  2.0, SIGMA_BIG, 2.5, 0.0 },
	{ "zs4k_s2",      4096.0,               1.0,  2.0, SIGMA_BIG, 2.5, 0.0, 24, 24, 1, 0, 1 },
	{ "zs4k_s3",      4096.0,               1.0,  2.0, SIGMA_BIG, 2.5, 0.0, 24, 24, 1, 0, 2 },
	{ "zs8k",         8192.0,               1.0,  2.0, SIGMA_BIG, 2.5, 0.0 },
	{ "zs8k_s2",      8192.0,               1.0,  2.0, SIGMA_BIG, 2.5, 0.0, 24, 24, 1, 0, 1 },
	{ "zs8k_s3",      8192.0,               1.0,  2.0, SIGMA_BIG, 2.5, 0.0, 24, 24, 1, 0, 2 },
	{ "zs16k",        16384.0,              1.0,  2.0, SIGMA_BIG, 2.5, 0.0 },
	{ "zs16k_s2",     16384.0,              1.0,  2.0, SIGMA_BIG, 2.5, 0.0, 24, 24, 1, 0, 1 },
	{ "zs16k_s3",     16384.0,              1.0,  2.0, SIGMA_BIG, 2.5, 0.0, 24, 24, 1, 0, 2 },
	{ "zs32k",        32768.0,              1.0,  2.0, SIGMA_BIG, 2.5, 0.0 },
	{ "zs32k_s2",     32768.0,              1.0,  2.0, SIGMA_BIG, 2.5, 0.0, 24, 24, 1, 0, 1 },
	{ "zs32k_s3",     32768.0,              1.0,  2.0, SIGMA_BIG, 2.5, 0.0, 24, 24, 1, 0, 2 },
	{ "zs64k",        65536.0,              1.0,  2.0, SIGMA_BIG, 2.5, 0.0 },
	{ "zs64k_s2",     65536.0,              1.0,  2.0, SIGMA_BIG, 2.5, 0.0, 24, 24, 1, 0, 1 },
	{ "zs64k_s3",     65536.0,              1.0,  2.0, SIGMA_BIG, 2.5, 0.0, 24, 24, 1, 0, 2 },
	// The ᾱ sweep at σ-max (owner 2026-08-05): three more zero-exchange
	// ladders — ᾱ = 2.0 / 1.5 / 1.0 (the validator floor) at σ = 4.488.
	// Together with zs (2.5) this maps the wide-well regime where the a10
	// anomaly lives (ᾱ=1 broke both the budget-onset rule and the fit x20).
	{ "za20_512",     512.0,   1.0, 2.0, SIGMA_BIG, 2.0, 0.0 },
	{ "za20_512_s2",  512.0,   1.0, 2.0, SIGMA_BIG, 2.0, 0.0, 24, 24, 1, 0, 1 },
	{ "za20_512_s3",  512.0,   1.0, 2.0, SIGMA_BIG, 2.0, 0.0, 24, 24, 1, 0, 2 },
	{ "za20_2k",      2048.0,  1.0, 2.0, SIGMA_BIG, 2.0, 0.0 },
	{ "za20_2k_s2",   2048.0,  1.0, 2.0, SIGMA_BIG, 2.0, 0.0, 24, 24, 1, 0, 1 },
	{ "za20_2k_s3",   2048.0,  1.0, 2.0, SIGMA_BIG, 2.0, 0.0, 24, 24, 1, 0, 2 },
	{ "za20_4k",      4096.0,  1.0, 2.0, SIGMA_BIG, 2.0, 0.0 },
	{ "za20_4k_s2",   4096.0,  1.0, 2.0, SIGMA_BIG, 2.0, 0.0, 24, 24, 1, 0, 1 },
	{ "za20_4k_s3",   4096.0,  1.0, 2.0, SIGMA_BIG, 2.0, 0.0, 24, 24, 1, 0, 2 },
	{ "za20_8k",      8192.0,  1.0, 2.0, SIGMA_BIG, 2.0, 0.0 },
	{ "za20_8k_s2",   8192.0,  1.0, 2.0, SIGMA_BIG, 2.0, 0.0, 24, 24, 1, 0, 1 },
	{ "za20_8k_s3",   8192.0,  1.0, 2.0, SIGMA_BIG, 2.0, 0.0, 24, 24, 1, 0, 2 },
	{ "za20_16k",     16384.0, 1.0, 2.0, SIGMA_BIG, 2.0, 0.0 },
	{ "za20_16k_s2",  16384.0, 1.0, 2.0, SIGMA_BIG, 2.0, 0.0, 24, 24, 1, 0, 1 },
	{ "za20_16k_s3",  16384.0, 1.0, 2.0, SIGMA_BIG, 2.0, 0.0, 24, 24, 1, 0, 2 },
	{ "za20_32k",     32768.0, 1.0, 2.0, SIGMA_BIG, 2.0, 0.0 },
	{ "za20_32k_s2",  32768.0, 1.0, 2.0, SIGMA_BIG, 2.0, 0.0, 24, 24, 1, 0, 1 },
	{ "za20_32k_s3",  32768.0, 1.0, 2.0, SIGMA_BIG, 2.0, 0.0, 24, 24, 1, 0, 2 },
	{ "za20_64k",     65536.0, 1.0, 2.0, SIGMA_BIG, 2.0, 0.0 },
	{ "za20_64k_s2",  65536.0, 1.0, 2.0, SIGMA_BIG, 2.0, 0.0, 24, 24, 1, 0, 1 },
	{ "za20_64k_s3",  65536.0, 1.0, 2.0, SIGMA_BIG, 2.0, 0.0, 24, 24, 1, 0, 2 },
	{ "za15_512",     512.0,   1.0, 2.0, SIGMA_BIG, 1.5, 0.0 },
	{ "za15_512_s2",  512.0,   1.0, 2.0, SIGMA_BIG, 1.5, 0.0, 24, 24, 1, 0, 1 },
	{ "za15_512_s3",  512.0,   1.0, 2.0, SIGMA_BIG, 1.5, 0.0, 24, 24, 1, 0, 2 },
	{ "za15_2k",      2048.0,  1.0, 2.0, SIGMA_BIG, 1.5, 0.0 },
	{ "za15_2k_s2",   2048.0,  1.0, 2.0, SIGMA_BIG, 1.5, 0.0, 24, 24, 1, 0, 1 },
	{ "za15_2k_s3",   2048.0,  1.0, 2.0, SIGMA_BIG, 1.5, 0.0, 24, 24, 1, 0, 2 },
	{ "za15_4k",      4096.0,  1.0, 2.0, SIGMA_BIG, 1.5, 0.0 },
	{ "za15_4k_s2",   4096.0,  1.0, 2.0, SIGMA_BIG, 1.5, 0.0, 24, 24, 1, 0, 1 },
	{ "za15_4k_s3",   4096.0,  1.0, 2.0, SIGMA_BIG, 1.5, 0.0, 24, 24, 1, 0, 2 },
	{ "za15_8k",      8192.0,  1.0, 2.0, SIGMA_BIG, 1.5, 0.0 },
	{ "za15_8k_s2",   8192.0,  1.0, 2.0, SIGMA_BIG, 1.5, 0.0, 24, 24, 1, 0, 1 },
	{ "za15_8k_s3",   8192.0,  1.0, 2.0, SIGMA_BIG, 1.5, 0.0, 24, 24, 1, 0, 2 },
	{ "za15_16k",     16384.0, 1.0, 2.0, SIGMA_BIG, 1.5, 0.0 },
	{ "za15_16k_s2",  16384.0, 1.0, 2.0, SIGMA_BIG, 1.5, 0.0, 24, 24, 1, 0, 1 },
	{ "za15_16k_s3",  16384.0, 1.0, 2.0, SIGMA_BIG, 1.5, 0.0, 24, 24, 1, 0, 2 },
	{ "za15_32k",     32768.0, 1.0, 2.0, SIGMA_BIG, 1.5, 0.0 },
	{ "za15_32k_s2",  32768.0, 1.0, 2.0, SIGMA_BIG, 1.5, 0.0, 24, 24, 1, 0, 1 },
	{ "za15_32k_s3",  32768.0, 1.0, 2.0, SIGMA_BIG, 1.5, 0.0, 24, 24, 1, 0, 2 },
	{ "za15_64k",     65536.0, 1.0, 2.0, SIGMA_BIG, 1.5, 0.0 },
	{ "za15_64k_s2",  65536.0, 1.0, 2.0, SIGMA_BIG, 1.5, 0.0, 24, 24, 1, 0, 1 },
	{ "za15_64k_s3",  65536.0, 1.0, 2.0, SIGMA_BIG, 1.5, 0.0, 24, 24, 1, 0, 2 },
	{ "za10_512",     512.0,   1.0, 2.0, SIGMA_BIG, 1.0, 0.0 },
	{ "za10_512_s2",  512.0,   1.0, 2.0, SIGMA_BIG, 1.0, 0.0, 24, 24, 1, 0, 1 },
	{ "za10_512_s3",  512.0,   1.0, 2.0, SIGMA_BIG, 1.0, 0.0, 24, 24, 1, 0, 2 },
	{ "za10_2k",      2048.0,  1.0, 2.0, SIGMA_BIG, 1.0, 0.0 },
	{ "za10_2k_s2",   2048.0,  1.0, 2.0, SIGMA_BIG, 1.0, 0.0, 24, 24, 1, 0, 1 },
	{ "za10_2k_s3",   2048.0,  1.0, 2.0, SIGMA_BIG, 1.0, 0.0, 24, 24, 1, 0, 2 },
	{ "za10_4k",      4096.0,  1.0, 2.0, SIGMA_BIG, 1.0, 0.0 },
	{ "za10_4k_s2",   4096.0,  1.0, 2.0, SIGMA_BIG, 1.0, 0.0, 24, 24, 1, 0, 1 },
	{ "za10_4k_s3",   4096.0,  1.0, 2.0, SIGMA_BIG, 1.0, 0.0, 24, 24, 1, 0, 2 },
	{ "za10_8k",      8192.0,  1.0, 2.0, SIGMA_BIG, 1.0, 0.0 },
	{ "za10_8k_s2",   8192.0,  1.0, 2.0, SIGMA_BIG, 1.0, 0.0, 24, 24, 1, 0, 1 },
	{ "za10_8k_s3",   8192.0,  1.0, 2.0, SIGMA_BIG, 1.0, 0.0, 24, 24, 1, 0, 2 },
	{ "za10_16k",     16384.0, 1.0, 2.0, SIGMA_BIG, 1.0, 0.0 },
	{ "za10_16k_s2",  16384.0, 1.0, 2.0, SIGMA_BIG, 1.0, 0.0, 24, 24, 1, 0, 1 },
	{ "za10_16k_s3",  16384.0, 1.0, 2.0, SIGMA_BIG, 1.0, 0.0, 24, 24, 1, 0, 2 },
	{ "za10_32k",     32768.0, 1.0, 2.0, SIGMA_BIG, 1.0, 0.0 },
	{ "za10_32k_s2",  32768.0, 1.0, 2.0, SIGMA_BIG, 1.0, 0.0, 24, 24, 1, 0, 1 },
	{ "za10_32k_s3",  32768.0, 1.0, 2.0, SIGMA_BIG, 1.0, 0.0, 24, 24, 1, 0, 2 },
	{ "za10_64k",     65536.0, 1.0, 2.0, SIGMA_BIG, 1.0, 0.0 },
	{ "za10_64k_s2",  65536.0, 1.0, 2.0, SIGMA_BIG, 1.0, 0.0, 24, 24, 1, 0, 1 },
	{ "za10_64k_s3",  65536.0, 1.0, 2.0, SIGMA_BIG, 1.0, 0.0, 24, 24, 1, 0, 2 },
	// SINGLE-DOMAIN twins of the map's >50 points (owner п.2 2026-08-05):
	// the k1d seam acquittal covered the OLD classes only; these close the
	// gap for the new ladders. 16x16 fits one domain at sigma=3; at 4.488 it
	// does not (78 > 75) — 13x12 there (w=63, h=48, centred at 37.5).
	{ "sd_ze64k",     65536.0, 1.0, 2.0, BASE_SIGMA, 4.0, 0.0, 16, 16 },
	{ "sd_ze64k_s2",  65536.0, 1.0, 2.0, BASE_SIGMA, 4.0, 0.0, 16, 16, 1, 0, 1 },
	{ "sd_ze64k_s3",  65536.0, 1.0, 2.0, BASE_SIGMA, 4.0, 0.0, 16, 16, 1, 0, 2 },
	{ "sd_ze32k",     32768.0, 1.0, 2.0, BASE_SIGMA, 4.0, 0.0, 16, 16 },
	{ "sd_ze32k_s2",  32768.0, 1.0, 2.0, BASE_SIGMA, 4.0, 0.0, 16, 16, 1, 0, 1 },
	{ "sd_ze32k_s3",  32768.0, 1.0, 2.0, BASE_SIGMA, 4.0, 0.0, 16, 16, 1, 0, 2 },
	{ "sd_zs64k",     65536.0, 1.0, 2.0, SIGMA_BIG, 2.5, 0.0, 13, 12 },
	{ "sd_zs64k_s2",  65536.0, 1.0, 2.0, SIGMA_BIG, 2.5, 0.0, 13, 12, 1, 0, 1 },
	{ "sd_zs64k_s3",  65536.0, 1.0, 2.0, SIGMA_BIG, 2.5, 0.0, 13, 12, 1, 0, 2 },
	// The β LADDER on the NEW WALL, run B (owner 2026-08-05): the CLEAN
	// production path after the 1а/1в machinery removal. Run A (with dither
	// N=2 + soft gate) measured flat zero across all β — these confirm the
	// tails were unnecessary. β=0 = the double control (A ≡ B there).
	{ "blB_b000",     16384.0, 1.0, 2.0, SIGMA_BIG, 1.0, 0.0,   24, 24, 1, 0, 0 },
	{ "blB_b000_s2",  16384.0, 1.0, 2.0, SIGMA_BIG, 1.0, 0.0,   24, 24, 1, 0, 1 },
	{ "blB_b000_s3",  16384.0, 1.0, 2.0, SIGMA_BIG, 1.0, 0.0,   24, 24, 1, 0, 2 },
	{ "blB_b001",     16384.0, 1.0, 2.0, SIGMA_BIG, 1.0, 0.001, 24, 24, 1, 0, 0 },
	{ "blB_b001_s2",  16384.0, 1.0, 2.0, SIGMA_BIG, 1.0, 0.001, 24, 24, 1, 0, 1 },
	{ "blB_b001_s3",  16384.0, 1.0, 2.0, SIGMA_BIG, 1.0, 0.001, 24, 24, 1, 0, 2 },
	{ "blB_b005",     16384.0, 1.0, 2.0, SIGMA_BIG, 1.0, 0.005, 24, 24, 1, 0, 0 },
	{ "blB_b005_s2",  16384.0, 1.0, 2.0, SIGMA_BIG, 1.0, 0.005, 24, 24, 1, 0, 1 },
	{ "blB_b005_s3",  16384.0, 1.0, 2.0, SIGMA_BIG, 1.0, 0.005, 24, 24, 1, 0, 2 },
	{ "blB_b050",     16384.0, 1.0, 2.0, SIGMA_BIG, 1.0, 0.05,  24, 24, 1, 0, 0 },
	{ "blB_b050_s2",  16384.0, 1.0, 2.0, SIGMA_BIG, 1.0, 0.05,  24, 24, 1, 0, 1 },
	{ "blB_b050_s3",  16384.0, 1.0, 2.0, SIGMA_BIG, 1.0, 0.05,  24, 24, 1, 0, 2 },
	{ "blB_b100",     16384.0, 1.0, 2.0, SIGMA_BIG, 1.0, 0.10,  24, 24, 1, 0, 0 },
	{ "blB_b100_s2",  16384.0, 1.0, 2.0, SIGMA_BIG, 1.0, 0.10,  24, 24, 1, 0, 1 },
	{ "blB_b100_s3",  16384.0, 1.0, 2.0, SIGMA_BIG, 1.0, 0.10,  24, 24, 1, 0, 2 },
	{ "blB_b500",     16384.0, 1.0, 2.0, SIGMA_BIG, 1.0, 0.5,   24, 24, 1, 0, 0 },
	{ "blB_b500_s2",  16384.0, 1.0, 2.0, SIGMA_BIG, 1.0, 0.5,   24, 24, 1, 0, 1 },
	{ "blB_b500_s3",  16384.0, 1.0, 2.0, SIGMA_BIG, 1.0, 0.5,   24, 24, 1, 0, 2 },
	// The FINALE (owner 2026-08-05): the za10 machinery ladder extended to
	// 128k/256k on the fixed wall — the validator now admits them honestly
	// (budget 0.0022/0.0044 at abar=1: only the Morse term scales with eps).
	{ "zf128k",       131072.0, 1.0, 2.0, SIGMA_BIG, 1.0, 0.0 },
	{ "zf128k_s2",    131072.0, 1.0, 2.0, SIGMA_BIG, 1.0, 0.0, 24, 24, 1, 0, 1 },
	{ "zf128k_s3",    131072.0, 1.0, 2.0, SIGMA_BIG, 1.0, 0.0, 24, 24, 1, 0, 2 },
	{ "zf256k",       262144.0, 1.0, 2.0, SIGMA_BIG, 1.0, 0.0 },
	{ "zf256k_s2",    262144.0, 1.0, 2.0, SIGMA_BIG, 1.0, 0.0, 24, 24, 1, 0, 1 },
	{ "zf256k_s3",    262144.0, 1.0, 2.0, SIGMA_BIG, 1.0, 0.0, 24, 24, 1, 0, 2 },
	{ "zf512k",       524288.0,  1.0, 2.0, SIGMA_BIG, 1.0, 0.0 },
	{ "zf512k_s2",    524288.0,  1.0, 2.0, SIGMA_BIG, 1.0, 0.0, 24, 24, 1, 0, 1 },
	{ "zf512k_s3",    524288.0,  1.0, 2.0, SIGMA_BIG, 1.0, 0.0, 24, 24, 1, 0, 2 },
	{ "zf1m",         1048576.0, 1.0, 2.0, SIGMA_BIG, 1.0, 0.0 },
	{ "zf1m_s2",      1048576.0, 1.0, 2.0, SIGMA_BIG, 1.0, 0.0, 24, 24, 1, 0, 1 },
	{ "zf1m_s3",      1048576.0, 1.0, 2.0, SIGMA_BIG, 1.0, 0.0, 24, 24, 1, 0, 2 },
	{ "zf2m",         2097152.0, 1.0, 2.0, SIGMA_BIG, 1.0, 0.0 },   // budget 0.0347 — the last legal octave
	{ "zf2m_s2",      2097152.0, 1.0, 2.0, SIGMA_BIG, 1.0, 0.0, 24, 24, 1, 0, 1 },
	{ "zf2m_s3",      2097152.0, 1.0, 2.0, SIGMA_BIG, 1.0, 0.0, 24, 24, 1, 0, 2 },
	// eps=1M reseed x10 (owner: the +31±8 point stands out of the row) —
	// fresh seeds 3..12, collision-free tags.
	{ "zg1m_a",       1048576.0, 1.0, 2.0, SIGMA_BIG, 1.0, 0.0, 24, 24, 1, 0, 3 },
	{ "zg1m_b",       1048576.0, 1.0, 2.0, SIGMA_BIG, 1.0, 0.0, 24, 24, 1, 0, 4 },
	{ "zg1m_c",       1048576.0, 1.0, 2.0, SIGMA_BIG, 1.0, 0.0, 24, 24, 1, 0, 5 },
	{ "zg1m_d",       1048576.0, 1.0, 2.0, SIGMA_BIG, 1.0, 0.0, 24, 24, 1, 0, 6 },
	{ "zg1m_e",       1048576.0, 1.0, 2.0, SIGMA_BIG, 1.0, 0.0, 24, 24, 1, 0, 7 },
	{ "zg1m_f",       1048576.0, 1.0, 2.0, SIGMA_BIG, 1.0, 0.0, 24, 24, 1, 0, 8 },
	{ "zg1m_g",       1048576.0, 1.0, 2.0, SIGMA_BIG, 1.0, 0.0, 24, 24, 1, 0, 9 },
	{ "zg1m_h",       1048576.0, 1.0, 2.0, SIGMA_BIG, 1.0, 0.0, 24, 24, 1, 0, 10 },
	{ "zg1m_i",       1048576.0, 1.0, 2.0, SIGMA_BIG, 1.0, 0.0, 24, 24, 1, 0, 11 },
	{ "zg1m_j",       1048576.0, 1.0, 2.0, SIGMA_BIG, 1.0, 0.0, 24, 24, 1, 0, 12 },
	// beta = 1e-4: trunc(beta*gap) < 1 e_int quantum for every gap these
	// scenes produce (gap <= ~50 u, quantum 2^-7) => the X1 deltas truncate
	// to 0 and the `d_my == 0 && d_n == 0` branch skips the WHOLE
	// transaction, velocities untouched — TRUE exchange-off, unlike 0.001
	// where spike-gated quanta still fire (xka10 moved +5020 u of e_buf).
	{ "kl_a10_z",     2000.0 * 36.0,        1.0,  2.0, BASE_SIGMA, 1.0, 0.0001 },
	{ "kl_a10_z_s2",  2000.0 * 36.0,        1.0,  2.0, BASE_SIGMA, 1.0, 0.0001, 24, 24, 1, 0, 1 },
	{ "kl_d16k_z",    16700.0 * DIAG_SCALE, 1.0,  2.0, BASE_SIGMA, AB_DIAG, 0.0001 },
	{ "kl_16k_z",     16700.0,              1.0,  2.0, BASE_SIGMA, ALPHA_BAR, 0.0001 },
	// The MICRO-PAIR probe (owner 2026-08-01): TWO molecules, ONE bond,
	// v0 = 0. The per-bond floor uniformity predicts ~3.4e-4 u/upd for the
	// eb2000 class. Pumps => the whole mystery reduces to a reproducible
	// two-body system (step-dump dissectable against the exact oscillator);
	// silent => the pump is COLLECTIVE (lattice modes x narrow loop).
	{ "micro_eb2000",  2000.0,              1.0,  0.0, BASE_SIGMA, ALPHA_BAR, 0.5, 2, 1 },
	{ "micro_eb16700", 16700.0,             1.0,  0.0, BASE_SIGMA, ALPHA_BAR, 0.5, 2, 1 },
	{ "micro_a10",     2000.0 * 36.0,       1.0,  0.0, BASE_SIGMA, 1.0, 0.5, 2, 1 },
	// VERDICT: the pair is SILENT (0.00000; eb16700 5e-5 = x500 below the
	// per-bond prediction) — the pump is COLLECTIVE. The bisection ladder
	// below hunts the minimal pumping system on the strongest class:
	// chain 3x1 (two collinear bonds), chain 8x1 (no transverse coupling),
	// rhomb 2x2 (first 2D loop), patch 3x3.
	{ "bis3x1_16k",    16700.0,             1.0,  0.0, BASE_SIGMA, ALPHA_BAR, 0.5, 3, 1 },
	{ "bis8x1_16k",    16700.0,             1.0,  0.0, BASE_SIGMA, ALPHA_BAR, 0.5, 8, 1 },
	{ "bis2x2_16k",    16700.0,             1.0,  0.0, BASE_SIGMA, ALPHA_BAR, 0.5, 2, 2 },
	{ "bis3x3_16k",    16700.0,             1.0,  0.0, BASE_SIGMA, ALPHA_BAR, 0.5, 3, 3 },
};
constexpr int N_LEGS = static_cast<int>(sizeof(LEGS) / sizeof(LEGS[0]));

// The validator's own formula, for the printed table (mu = m/2, like pair).
// Wall retype 2026-08-01: the bond core's WCA rides eps_M, so the budget is
// (2*abar^2*eps_B + 57*eps_M)*dt^2/(mu*sigma^2) — the 57*eps_B term is gone.
double budget_of(const Leg& l)
{
	const double m  = BASE_MASS * l.mass_scale;
	const double mu = 0.5 * m;
	const double eps_m = BASE_EPS_M * l.mass_scale;
	return (2.0 * l.abar * l.abar * l.eps_b + 57.0 * eps_m) * 1e-6
	     / (mu * l.sigma * l.sigma);
}

std::string catalog_json(const Leg& l)
{
	// The control scales eps_M and c WITH the mass so the melt window (T_buf
	// = E/c) and every force-to-mass ratio stay put — full dynamic scaling.
	const double mass  = BASE_MASS * l.mass_scale;
	const double eps_m = BASE_EPS_M * l.mass_scale;
	const double c     = BASE_C * l.mass_scale;
	char buf[1024];
	std::snprintf(buf, sizeof(buf),
		R"({"version":5,
		    "atoms":[{"name":"P","mass":%.6f,"sigma":%.4f,"epsilon":%.6f,"color":"8FBF7F","size":%.4f,
		              "bond":{"eps_B":%.4f,"alpha_bar":%.1f}}],
		    "molecules":[{"name":"Part","momentOfInertia":0.0,"bondable":true,"c":%.6f,
		                  "melt_window":{"T_lo":%.1f,"T_hi":%.1f},
		                  "color":"8FBF7F","size":%.4f,"sites":[{"atom":"P","x":0.0,"y":0.0}]}]})",
		mass, l.sigma, eps_m, l.sigma,
		l.eps_b, l.abar, c, T_LO, T_HI, l.sigma);
	return std::string(buf);
}

// ---- helpers ---------------------------------------------------------------

void run_updates(int n)
{
	for (int i = 0; i < n; ++i) SimAPI_Update();
}

// splitmix64 — deterministic per-molecule kick directions (fixed seed).
uint64_t splitmix(uint64_t x)
{
	x += 0x9E3779B97F4A7C15ull;
	x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ull;
	x = (x ^ (x >> 27)) * 0x94D049BB133111EBull;
	return x ^ (x >> 31);
}

// Spawn the hex patch as ONE atomic bonded batch (autoBonds: at step
// a = 2^(1/6)*sigma every nearest-neighbour pair sits inside the
// sigma..sqrt(2)*sigma formation window — the library derives the hex graph).
// Returns accepted count (== requested or 0: bonded batches are atomic).
int spawn_body(double v0, double sigma, int cols, int rows, unsigned seed_off = 0)
{
	const uint64_t seed = KICK_SEED + 0x51ED2705ull * seed_off;
	const double a  = 1.122462048 * sigma;
	const double dy = a * 0.8660254038;
	std::vector<SpawnMoleculeRequest> reqs;
	reqs.reserve(static_cast<size_t>(cols) * rows);
	const double w = (cols - 1) * a + 0.5 * a;
	const double h = (rows - 1) * dy;
	double svx = 0.0, svy = 0.0;
	for (int j = 0; j < rows; ++j) {
		for (int i = 0; i < cols; ++i) {
			SpawnMoleculeRequest r{};
			r.moleculeTypeId = 0;
			r.worldX = CX - 0.5 * w + i * a + ((j & 1) ? 0.5 * a : 0.0);
			r.worldY = CY - 0.5 * h + j * dy;
			const uint64_t hsh = splitmix(seed
				+ 1000003ull * static_cast<uint64_t>(j * cols + i));
			const double ang = 6.283185307179586
				* (static_cast<double>(hsh >> 11) / 9007199254740992.0);
			r.velocityX = static_cast<float>(v0 * std::cos(ang));
			r.velocityY = static_cast<float>(v0 * std::sin(ang));
			svx += r.velocityX; svy += r.velocityY;
			reqs.push_back(r);
		}
	}
	// Zero the COM drift so the body stands (a walking body meets the zone
	// edge; the excitation must be internal jiggle, not translation).
	const float mvx = static_cast<float>(svx / reqs.size());
	const float mvy = static_cast<float>(svy / reqs.size());
	for (SpawnMoleculeRequest& r : reqs) { r.velocityX -= mvx; r.velocityY -= mvy; }

	std::vector<SpawnResult> res(reqs.size());
	return SimAPI_SpawnMolecules(reqs.data(), static_cast<int>(reqs.size()),
	                             res.data(), 0, nullptr, 0, /*autoBonds*/1);
}

// Live census through the debug dumps: molecules landed + bond halves.
struct Census {
	long long molecules = 0;
	long long halves = 0;
	bool ok = false;
};

Census census(const char* mtag, const char* btag)
{
	Census c;
	const std::string mp = harness::out_path(mtag);
	const std::string bp = harness::out_path(btag);
	cudaDeviceSynchronize();
	LmolDump d;
	if (!SimAPI_DebugDumpMolecules(mp.c_str(), 0) || !load_lmol_dump(mp.c_str(), d)) return c;
	c.molecules = static_cast<long long>(d.total_molecules());
	LbndDump bd;
	if (!SimAPI_DebugDumpBonds(bp.c_str(), 0) || !load_lbnd_dump(bp.c_str(), bd)) return c;
	for (const auto& db : bd.domains) {
		for (size_t r = 0; r < db.partner_count.size(); ++r) c.halves += db.partner_count[r];
	}
	c.ok = true;
	return c;
}

struct LegResult {
	Census c0, c1;
	double drift = 0.0;         // closed Delta(E_total) - Delta(sources), units
	double rate = 0.0;          // units per update
	double band_lo = 0.0, band_hi = 0.0;
	double e_kick = 0.0;        // injected kinetic energy, units
	double tb0 = 0.0, tb1 = 0.0;
	double updates = 0.0;
	long long shortfall_q = 0;
	bool ok = false;
};

bool leg_run(const Leg& l_in, int metered, LegResult& out)
{
	// The snap mode routes sigma through the ENGINE's own int8 quantizer so
	// the catalog sigma, the spawn lattice and the force r_e agree exactly.
	Leg l = l_in;
	if (l.snap) {
		l.sigma = 2.0 * static_cast<double>(
			particle_craft::data_set::sigma_half_t(
				static_cast<float>(l.sigma / 2.0)).to_float());
	}
	const std::string json = catalog_json(l);
	if (!harness::check(SimAPI_SetSubstances(json.c_str()) == 1,
		(std::string("bonddrift[") + l.tag + "]: catalog accepted").c_str())) return false;

	EmptyStrategyParameters empty{};
	const auto gen = createWorldGenSettings(empty);
	SimPhysicsSettings phys{};
	phys.gravity             = 0.0f;
	phys.bond.enabled        = 1;
	phys.bond.formation      = 0;
	phys.energy.enabled      = 1;
	phys.energy.exchangeBeta = static_cast<float>(l.beta);
	SimSettings s{ phys, gen, { 0, 0, 256 } };
	if (!harness::check(SimAPI_Initialize(s) != 0,
		(std::string("bonddrift[") + l.tag + "]: init").c_str())) return false;
	SimAPI_DebugSetExchangeSyncFrame(l.sync);
	bool ok = false;
	if (harness::check(activate_zone_no_tick(-1, 3, 9),
		(std::string("bonddrift[") + l.tag + "]: zone up").c_str())) {

		const int accepted = spawn_body(l.v0, l.sigma, l.cols, l.rows,
			static_cast<unsigned>(l.seed_off));
		const int wanted = l.cols * l.rows;
		out.e_kick = 0.5 * BASE_MASS * l.mass_scale * l.v0 * l.v0 * wanted;
		run_updates(SETTLE);
		out.c0 = census((std::string("bd_") + l.tag + "_0.lmol").c_str(),
		                (std::string("bd_") + l.tag + "_0.lbnd").c_str());
		// The engine_test trap: the API accept is optimistic — believe only
		// the dump. A body that never landed measures nothing.
		if (harness::check(accepted == wanted && out.c0.ok && out.c0.molecules == wanted,
			(std::string("bonddrift[") + l.tag + "]: body landed whole").c_str())) {

			const std::string mp = harness::out_path(
				(std::string("bd_") + l.tag + "_meter.txt").c_str());
			SimAPI_SetEnergyMeter(METER_STRIDE, 0, mp.c_str());
			run_updates(metered);
			cudaDeviceSynchronize();
			SimAPI_SetEnergyMeter(0, 0, nullptr);
			out.c1 = census((std::string("bd_") + l.tag + "_1.lmol").c_str(),
			                (std::string("bd_") + l.tag + "_1.lbnd").c_str());

			MeterFileData m;
			if (harness::check(load_meter_file(mp, m) && m.records.size() >= 2,
				(std::string("bonddrift[") + l.tag + "]: meter series").c_str())) {
				const std::vector<MeterRecord> r = m.layer(0);
				const auto closed = [&r](size_t i0, size_t i1) {
					return (r[i1].e_total() - r[i0].e_total())
					     - (r[i1].de_sources() - r[i0].de_sources());
				};
				out.updates = static_cast<double>(
					r.back().v[MeterRecord::UPDATE] - r.front().v[MeterRecord::UPDATE]);
				out.drift = closed(0, r.size() - 1);
				out.rate = out.drift / out.updates;
				out.band_lo = 1e300; out.band_hi = -1e300;
				const size_t nseg = 10;
				for (size_t k = 0; k < nseg; ++k) {
					const size_t i0 = k * (r.size() - 1) / nseg;
					const size_t i1 = (k + 1) * (r.size() - 1) / nseg;
					if (i1 <= i0) continue;
					const double du = static_cast<double>(
						r[i1].v[MeterRecord::UPDATE] - r[i0].v[MeterRecord::UPDATE]);
					const double rate = closed(i0, i1) / du;
					out.band_lo = std::fmin(out.band_lo, rate);
					out.band_hi = std::fmax(out.band_hi, rate);
				}
				const double c_eff = BASE_C * l.mass_scale;
				const long long n = r.front().v[MeterRecord::N_MOLECULES];
				out.tb0 = (n > 0) ? r.front().e_buf_units() / n / c_eff : 0.0;
				out.tb1 = (n > 0) ? r.back().e_buf_units() / n / c_eff : 0.0;
				out.shortfall_q = r.back().v[MeterRecord::U_FADE_SHORTFALL]
				                - r.front().v[MeterRecord::U_FADE_SHORTFALL];
				out.ok = out.c1.ok;
				ok = true;
			}
		}
	}
	SimAPI_Shutdown();
	return ok;
}

}

int RunBondDrift(int updates, const char* filter)
{
	using namespace bonddrift_test;
	using namespace harness;

	std::printf("\n=== bonddrift (NVE drift of a spawned bond solid vs stiffness budget) ===\n");
	std::printf("body %dx%d hex Part (m %.0f, sigma %.1f, abar per leg, window {%.0f,%.0f}), "
		"settle %d, metered %d upd%s%s\n\n",
		COLS, ROWS, BASE_MASS, BASE_SIGMA, T_LO, T_HI, SETTLE, updates,
		filter ? ", filter: " : "", filter ? filter : "");

	// Comma-separated substring filter (owner 2026-08-05).
	const auto leg_selected = [filter](const char* tag) {
		if (filter == nullptr || filter[0] == '\0') return true;
		const std::string t(tag);
		std::string items(filter);
		size_t pos = 0;
		while (pos <= items.size()) {
			const size_t comma = items.find(',', pos);
			const size_t end = (comma == std::string::npos) ? items.size() : comma;
			if (end > pos && t.find(items.substr(pos, end - pos)) != std::string::npos)
				return true;
			if (comma == std::string::npos) break;
			pos = comma + 1;
		}
		return false;
	};

	LegResult res[N_LEGS];
	SECTION("legs");
	for (int i = 0; i < N_LEGS; ++i) {
		const Leg& l = LEGS[i];
		if (!leg_selected(l.tag)) continue;
		std::printf("-- %-13s eps_B %8.1f  abar %.2f  m %5.2f  sigma %.3f  v0 %.0f  budget %.5f\n",
			l.tag, l.eps_b, l.abar, BASE_MASS * l.mass_scale, l.sigma, l.v0, budget_of(l));
		if (!leg_run(l, updates, res[i])) continue;
		const LegResult& o = res[i];
		std::printf("   drift %+10.2f u (%+.5f u/upd)  band [%+.5f, %+.5f]  "
			"%.1f%% of kick/2500  T %.1f->%.1f  bonds %lld->%lld  shortfall %lld\n",
			o.drift, o.rate, o.band_lo, o.band_hi,
			(o.e_kick > 0.0) ? 100.0 * o.drift / o.e_kick : 0.0,
			o.tb0, o.tb1, o.c0.halves / 2, o.c1.halves / 2, o.shortfall_q);
		char msg[160];
		std::snprintf(msg, sizeof(msg),
			"bonddrift[%s]: fade silent (shortfall %lld q)", l.tag, o.shortfall_q);
		check(o.shortfall_q == 0, msg);
		std::snprintf(msg, sizeof(msg),
			"bonddrift[%s]: bond graph intact over the span (%lld -> %lld halves)",
			l.tag, o.c0.halves, o.c1.halves);
		check(o.c0.halves == o.c1.halves, msg);
	}

	SECTION("summary");
	std::printf("\n  %-13s %9s %6s %8s %9s %12s %12s %10s\n",
		"leg", "eps_B", "abar", "budget", "drift u", "u/upd", "%kick/2.5k", "%kick/360k");
	for (int i = 0; i < N_LEGS; ++i) {
		const Leg& l = LEGS[i];
		const LegResult& o = res[i];
		if (!leg_selected(l.tag)) continue;
		if (!o.ok) { std::printf("  %-13s   (leg failed)\n", l.tag); continue; }
		// %/360k: linear extrapolation per the owner's instruction —
		// the conventional hour (100 updates/s => 360000 updates).
		const double pk = (o.e_kick > 0.0) ? 100.0 * o.drift / o.e_kick : 0.0;
		std::printf("  %-13s %9.1f %6.2f %8.5f %+9.1f %+12.5f %+12.2f %+10.1f\n",
			l.tag, l.eps_b, l.abar, budget_of(l), o.drift, o.rate, pk,
			pk * 360000.0 / o.updates);
	}
	std::printf("\n  raw meter files: test_out/bd_<leg>_meter.txt (schema 2, stride %d)\n",
		METER_STRIDE);

	return summary();
}
