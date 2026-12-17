#include "active_domains_index.h"
#include "gcore/cuda_utils.h"
#include "gcore/log_macro.h"


namespace igw
{
		namespace active
		{
			namespace cuda_utils = ::gcore::cuda_utils;

			ActiveDomainsIndex::ActiveDomainsIndex(const int max_domains, const bool has_back, const size_t aux_block_size, cudaStream_t sim_stream) :
				domains_index(max_domains),
				working_set(max_domains, has_back, aux_block_size),
				neighbors_manager(nullptr),
				domains_count(0),
				capacity(max_domains),
				m_sim_stream(sim_stream) {
				initialize();
			}

			ActiveDomainsIndex::~ActiveDomainsIndex() {
				free();
			}

			void ActiveDomainsIndex::initialize() {
				neighbors_manager = new NeighborsManager(&domains_index, capacity);
				domains_count = 0;
				// Fresh event = already signaled -> the first apply_deltas never waits.
				cuda_utils::eventCreate(&m_guard_event);
			}

			void ActiveDomainsIndex::free() {
				delete neighbors_manager;
				neighbors_manager = nullptr;
				domains_count = 0;
				if (m_guard_event != nullptr) {
					cuda_utils::eventDestroy(m_guard_event);
					m_guard_event = nullptr;
				}
			}

			// ============================================================================
			// Internal operations (UniPos)
			// ============================================================================

			void ActiveDomainsIndex::add_domain(UniPos position, const DomainPointers& domain_pointer) {
				// Defensive: with apply_deltas removing before adding and pre-checking the
				// projected count, this is unreachable — hitting it means a broken invariant
				// upstream, so shout instead of silently dropping the domain (the refusal
				// itself stays: writing OOB into the DomainsIndex/WorkingSet arrays is worse).
				if (domains_count >= capacity) {
					LOG_ERROR("ActiveDomainsIndex::add_domain: index full (count=" +
							  std::to_string(domains_count) +
							  " capacity=" + std::to_string(capacity) +
							  "), domain dropped — apply_deltas invariant violated");
					return;
				}
				const int new_index = domains_count;
				domains_index.add_domain(position, new_index);
				neighbors_manager->add_domain(new_index, position);
				working_set.add_domain(domain_pointer, new_index);
				domains_count++;
			}

			void ActiveDomainsIndex::remove_domain(UniPos position) {
				int domain_index = domains_index.get_domain_index(position);
				if (domain_index < 0) {
					// Defensive: the position is not registered. The domain may have been
					// dropped by a previous apply_deltas due to a capacity overflow,
					// and the delta calculator is now asking to remove it. Skip.
					return;
				}
				neighbors_manager->exclude_domain(domain_index);
				domains_index.remove_domain(position);

				int last_domain_index = domains_count - 1;
				if (domain_index < last_domain_index) {
					UniPos last_domain_position;
					if (domains_index.try_get_position_by_index(last_domain_index, last_domain_position)) {
						domains_index.update_domain_index(last_domain_position, domain_index);
						working_set.move_domain(last_domain_index, domain_index);
						neighbors_manager->move_domain(last_domain_index, domain_index, last_domain_position);
					}
					else {
						// Index state already corrupt for that slot (used to throw ->
						// std::terminate in the DLL). Skip the compaction move, keep the
						// count consistent, and limp on in degraded mode.
						LOG_ERROR("ActiveDomainsIndex::remove_domain: index/position tables "
								  "inconsistent for slot " + std::to_string(last_domain_index) +
								  " — compaction move skipped (degraded mode)");
					}
				}

				domains_count--;
			}

			// ============================================================================
			// Batch operations (public interface)
			// ============================================================================

			bool ActiveDomainsIndex::apply_deltas(const DomainsUpdateSet& deltas, const DomainPointers* domain_pointers) {
				const int to_add    = static_cast<int>(deltas.domains_to_add.size());
				const int to_remove = static_cast<int>(deltas.domains_to_remove.size());
				const int projected = domains_count + to_add - to_remove;

				if (projected > capacity) {
					// Log only once so we don't spam every frame in degraded mode.
					static bool overflow_logged = false;
					if (!overflow_logged) {
						LOG_ERROR("ActiveDomainsIndex::apply_deltas: capacity exceeded "
								  "(current=" + std::to_string(domains_count) +
								  " +add=" + std::to_string(to_add) +
								  " -remove=" + std::to_string(to_remove) +
								  " -> projected=" + std::to_string(projected) +
								  " > capacity=" + std::to_string(capacity) +
								  "). Delta dropped — request more domains than the "
								  "build supports. Subsequent overflows suppressed.");
						overflow_logged = true;
					}
					return false;
				}

				// D2 guard — the point of reuse: add/remove below MUTATE the pinned host
				// tables (h_offsets / cpu_neighbors), which the PREVIOUS rebuild's async
				// upload may still be reading (the copy executes when the stream reaches
				// it, not when it was enqueued). Wait for that upload to have actually
				// run. Many steps elapse between rebuilds -> virtually always already
				// signaled (no-op); worst case (back-to-back rebuilds) it waits out the
				// in-flight queue on our own stream only — never a device-wide barrier.
				cuda_utils::eventSync(m_guard_event);

				// Remove BEFORE add: the capacity check above bounds only the FINAL count,
				// while peak occupancy is order-dependent — add-first peaks at
				// domains_count + to_add and silently drops adds when the set is near full
				// (worst case, full replacement at capacity: every add dropped -> empty world).
				// Remove-first keeps occupancy <= max(current, projected) <= capacity at every
				// point. The final state is order-independent: add/remove position sets are
				// disjoint (rect diff / distinct world index) and neighbor links are re-derived
				// from the index on every add/move.
				remove_domains(
					deltas.domains_to_remove.data(),
					to_remove,
					deltas.remove_world_index);
				add_domains(
					deltas.domains_to_add.data(),
					to_add,
					deltas.add_world_index,
					domain_pointers);
				sync_to_gpu();
				return true;
			}

			void ActiveDomainsIndex::add_domains(const int2* positions, int count, int world_index, const DomainPointers* pointers) {
				if (count <= 0) return;
				for (int i = 0; i < count; i++) {
					UniPos uni_pos(world_index, positions[i]);
					add_domain(uni_pos, pointers[i]);
				}
			}

			void ActiveDomainsIndex::remove_domains(const int2* positions, int count, int world_index) {
				if (count <= 0) return;
				for (int i = 0; i < count; i++) {
					UniPos uni_pos(world_index, positions[i]);
					remove_domain(uni_pos);
				}
			}

			void ActiveDomainsIndex::sync_to_gpu() {
				// Both uploads async on the sim stream (D2); one event after the second
				// copy covers both (same stream, FIFO). No host stall, no null-stream
				// device-wide barrier.
				working_set.sync_to_gpu(m_sim_stream);
				neighbors_manager->sync_to_gpu(m_sim_stream);
				cuda_utils::eventRecord(m_guard_event, m_sim_stream);
			}

			// ============================================================================
			// Queries
			// ============================================================================

			int ActiveDomainsIndex::get_domain_index(int2 position, int world_index) const {
				return domains_index.get_domain_index(UniPos(world_index, position));
			}

			std::vector<int> ActiveDomainsIndex::get_domain_indexes(const int2* positions, int count, int world_index) const {
				if (count <= 0) return {};
				std::vector<int> domain_indexes;
				domain_indexes.reserve(count);
				for (int i = 0; i < count; i++) {
					UniPos uni_pos(world_index, positions[i]);
					domain_indexes.push_back(domains_index.get_domain_index(uni_pos));
				}
				return domain_indexes;
			}

		}
}
