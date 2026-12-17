#pragma once

#include <cstdint>
#include "storage/domain_content_provider.h"
#include "shared_structures.h"
#include "core/substances/substances_data.h"

namespace particle_craft::domains_management {
    using BondLatticeFillStrategyParameters = core::shared::BondLatticeFillStrategyParameters;

    namespace storage
    {
        // Bond storage test fill (docs/bond_storage_plan.md §4): molecules =
        // the uniform hex lattice (template, the UniformDomainParticleFiller
        // reuse); tags + static bonds + catalog mappings = the
        // generate_domains hook (per FIRST-CREATED domain, world position in
        // hand — the hash MUST fold it in: template-identical domains would
        // otherwise mint one tag set for the whole world). The hook is a pure
        // function of (position, seed) — the regeneration contract holds.
        // Bonds: grid-graph lattice neighbors (degree <= 4), both halves
        // local at birth; cross-domain bonds then ARISE via drift/transfer.
        // Front layer only (bonds are intra-layer; tests run one layer).
        class BondLatticeFillStrategy : public igw::storage::DomainContentProvider {
        public:
            using Parameters = BondLatticeFillStrategyParameters;
            static constexpr const char* NAME = "BondLatticeFillStrategyParameters";
        private:
            Parameters params;
            substances::SubstancesData substances;
            // BondCatalog byte offset inside the content block (content_layout.h);
            // a plain uint32_t so this header stays cl.exe-safe for the factory TU.
            uint32_t bond_catalog_off = 0;

            // Lazy device staging for the generate hook (slot ptrs + positions).
            void** d_fronts = nullptr;
            int2*  d_positions = nullptr;
            int    staging_capacity = 0;

        public:
            // Throws std::invalid_argument when the world is not bond-enabled
            // (bond_catalog_off == 0) — the fill scenario must know the mode,
            // a silent no-bond fill would void every test downstream.
            BondLatticeFillStrategy(const Parameters& parameters,
                const substances::SubstancesData& substances_data,
                uint32_t bond_catalog_offset);
            ~BondLatticeFillStrategy() override;

            void free() override;

            void prepare_template(
                void* d_back_template,
                void* d_front_template,
                size_t domain_block_size) override;

            void generate_domains(
                const igw::storage::DomainSlot* slots,
                const int2* positions,
                int count,
                cudaStream_t stream) override;
        };
    }
}
