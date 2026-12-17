#pragma once

#include "core/domain_grid_rect.h"
#include "core/domain_offset.h"
#include "core/error_sink.h"
#include "core/uni_pos.h"
#include "core/igw_config.h"
#include "active/active_domains_index.h"
#include "active/constant_active_domains_registry.h"
#include "active/domain_neighbors.h"
#include "active/domains_update_calculator.h"
#include "storage/storage_controller.h"
#include "rebuild_protocol.h"
#include <cuda_runtime.h>
#include <cstdint>
#include <filesystem>
#include <memory>
#include <vector>


namespace igw
{
	// ============================================================================
	// InfiniteGpuWorld — the library facade
	// ============================================================================
	//
	// GPU data management for a connected, potentially unbounded 2D world:
	// a camera-driven ACTIVE set of fixed-size domains backed by spatial paging
	// (VRAM pages + disk cache + whole-world save/load). Content is OPAQUE:
	// the consumer describes it by size only (content_block_size / aux_block_size)
	// and types the published device surface itself (see typed_world.h).
	//
	// Threading contract: one owning thread drives the frame protocol
	// (request_target / poll_and_apply / make-step queries); heavy work (disk,
	// H2D/D2H, init kernels) runs on internal background threads. Construction
	// and destruction happen on the owning thread; the destructor drains all
	// background work.

	struct Config {
		// Disk cache directory for evicted pages (empty -> ./cache).
		std::filesystem::path cache_dir;
		// Sticky-error hook for background-thread failures (nullptr = log only).
		ErrorSink error_sink = nullptr;
		// The consumer's compute stream: active-table uploads ride it so stream
		// FIFO orders them before the consumer's next kernels.
		cudaStream_t compute_stream = nullptr;
		// Page-prefetch ring beyond the requested active rect (in domains):
		// pages of the expanded rect are kept resident so a normal pan hits the
		// zero-lag fast path. Purely internal policy — the ACTIVE set is always
		// exactly the requested rect.
		int prefetch_margin = 1;
	};

	struct WorldDesc {
		// Content provider: template fill + optional per-domain generation hook
		// (see storage/domain_content_provider.h). Owned by the world for its lifetime.
		std::unique_ptr<storage::DomainContentProvider> provider;
		// Byte size of one content block (the consumer's domain struct).
		size_t content_block_size = 0;
		// Per-slot AUX scratch element size (0 = no scratch). Scratch is
		// zero-initialized once, never paged and never shuffled — per-slot
		// working memory the consumer rebuilds each step.
		size_t aux_block_size = 0;
		// Consumer content schema version: stamped into every saved page and
		// validated on load — a save with a different value is rejected loudly
		// (the content bytes are opaque here; only the consumer knows their
		// layout, so only the consumer can bump this).
		uint32_t content_version = 0;
		// Runtime topology: two content layers (back+front) or front-only.
		bool   two_layers = true;
		// Active-set capacity (slots). The first world's value sizes the shared
		// active tables.
		int    active_capacity = config::ACTIVE_DOMAINS_MAX_COUNT;
	};

	// Raw device surface of the active set (typed by the consumer — accessor.cuh).
	struct RawActiveView {
		void** back_slots = nullptr;
		void** front_slots = nullptr;
		DomainOffsets** offsets = nullptr;
		void*  back_aux = nullptr;
		void*  front_aux = nullptr;
		// Byte stride of one aux slot (== aux_block_size). The consumer's typed
		// accessor strides the [capacity x block] aux array by this (D2 sweep).
		size_t aux_stride = 0;
		DomainNeighbors* neighbors = nullptr;
		int    count = 0;
	};

	class InfiniteGpuWorld {
	public:
		explicit InfiniteGpuWorld(Config config);
		~InfiniteGpuWorld();   // drains background work, frees all GPU state

		InfiniteGpuWorld(const InfiniteGpuWorld&) = delete;
		InfiniteGpuWorld& operator=(const InfiniteGpuWorld&) = delete;

		// ====================================================================
		// Worlds
		// ====================================================================

		// Register THE world. Creates the shared active tables (capacity /
		// topology / aux size are taken from the descriptor). Returns the
		// world index (0), or -1 on a rejected repeat call.
		//
		// SINGLE-WORLD CONTRACT: exactly one world per instance. The
		// multi-world plumbing (UniPos.world_id, per-world page managers,
		// world indices in deltas) is present but FENCED OFF — a second call
		// is rejected. Reason: switching worlds today leaks the old world's
		// pages in VRAM (the eviction-protection rect passed on the switch is
		// the old world's own full rect, and the calculators never revisit
		// it) and Sim-side content edits resolve against world 0 regardless.
		// If switchable worlds become a feature, fix that list first
		// (review 2026-07: L18 + M3, per-world pinned-pool sizing,
		// save/load + const-active audit on switch).
		int add_world(WorldDesc desc);

		// ====================================================================
		// Frame protocol (owning thread) — deferred-rebuild state machine
		// ====================================================================

		// Store the target active rect (latest-wins, coalescable). Returns a
		// ticket identifying this target; poll_and_apply() reports the ticket
		// whose swap got applied, so the consumer can map applied sets back to
		// its own stamps (e.g. the camera a rect was built from).
		uint64_t request_target(const GridRect& active_rect, int world_index);

		// Drive the machine one step: finish an in-flight rebuild (poll -> join
		// -> swap -> eviction save), then start a new one for a pending target.
		// Call every owner iteration. Returns the applied target's ticket, or 0
		// if no swap was applied.
		uint64_t poll_and_apply();

		// True while a background load is in flight — keep polling.
		bool rebuild_in_flight() const { return m_protocol.in_flight(); }

		// True when the machine holds unconsumed input (target or staged
		// constant-active changes) — keep polling.
		bool rebuild_pending() const;

		// ====================================================================
		// Constant-active zones (rect in domain-grid coordinates)
		// ====================================================================

		// Mark + schedule activation of not-yet-active domains. Returns the
		// number of newly marked domains, -1 on capacity overflow (nothing applied).
		int set_constant_active(const GridRect& rect, int world_index);
		// Unmark; domains outside the current active rect are scheduled for removal.
		int clear_constant_active(const GridRect& rect, int world_index);
		int clear_all_constant_active(int world_index);
		int constant_active_count() const { return m_registry.get_constant_active_count(); }

		// Bounding rect (domain-grid coords) of the world's constant-active
		// positions; GridRect::empty() when none are marked. Consumers that
		// need a stable simulation footprint (e.g. long-range field grids)
		// size their storage over this rect.
		GridRect constant_active_bounds(int world_index) const {
			const std::vector<int2> positions = m_registry.get_positions(world_index);
			if (positions.empty()) return GridRect::empty();
			int2 lo = positions[0];
			int2 hi = positions[0];
			for (const int2& p : positions) {
				if (p.x < lo.x) lo.x = p.x;
				if (p.y < lo.y) lo.y = p.y;
				if (p.x > hi.x) hi.x = p.x;
				if (p.y > hi.y) hi.y = p.y;
			}
			return GridRect(lo, hi);
		}

		// ====================================================================
		// Device surface + queries
		// ====================================================================

		RawActiveView view();
		int domain_index(int2 position, int world_index) const;
		int active_count() const;
		int capacity() const;

		// ====================================================================
		// Persistence / synchronization
		// ====================================================================

		// Async whole-world save: blocks only on the D2H snapshot; compression
		// and file writes continue on a background thread (poll save_in_progress).
		void save_worlds(const std::filesystem::path& save_dir);
		bool save_in_progress() const { return m_storage.save_in_progress(); }
		// Seed the cache from a save folder. Call after add_world, before the
		// first request_target. False = the save was rejected (format /
		// content_version mismatch — loud errors in the log, nothing imported).
		bool load_worlds(const std::filesystem::path& save_dir);
		// Barrier: joins background threads, flushes pending eviction batches.
		void sync() { m_storage.sync(); }

		const std::filesystem::path& cache_dir() const { return m_storage.cache_dir(); }

	private:
		Config m_config;

		// Shared active tables (created by the first add_world) + per-world storage.
		std::unique_ptr<active::ActiveDomainsIndex> m_active;
		active::ConstantActiveDomainsRegistry m_registry;
		storage::StorageController m_storage;

		// Delta calculators (stateful: previous rect + world).
		active::DomainsUpdateCalculator m_active_calc;
		active::DomainsUpdateCalculator m_storage_calc;

		// --- deferred-rebuild machine (Ход 3: decisions/order live in the
		// sans-IO protocol; the facade holds the payloads and executes) ---
		RebuildProtocol m_protocol;
		GridRect m_pending_rect;         // payload of the pending target
		int      m_pending_world = 0;
		active::DomainsUpdateSet m_flight_deltas;    // payload of the flight
		active::DomainsUpdateSet m_storage_deltas;   // executed by StartStorageUpdate

		// Staged constant-active changes, folded into the next rebuild of their
		// world (validated against LIVE state at merge time).
		std::vector<UniPos> m_pending_const_add;
		std::vector<UniPos> m_pending_const_remove;

		bool has_pending_const(int world_index) const;
		// Command executors (fed back into the protocol pump)
		bool apply_swap();
		RebuildProtocol::DeltasReport compute_flight_deltas();
	};
}
