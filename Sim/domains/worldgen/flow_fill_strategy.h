#pragma once

#include "storage/domain_content_provider.h"
#include "shared_structures.h"
#include "core/substances/substances_data.h"


namespace particle_craft::domains_management {
    using FlowFillStrategyParameters = core::shared::FlowFillStrategyParameters;

    namespace storage
    {
        // Directional-flow strategy: each domain is filled
        // with particles in a hexagonal lattice (as in UniformFillStrategy),
        // but every particle's velocity is the same:
        // v = flowSpeed × (cos direction, sin direction).
        class FlowFillStrategy : public igw::storage::DomainContentProvider {
        public:
            using Parameters = FlowFillStrategyParameters;
            // Factory key. Must equal the C# params type name (typeof(T).Name
            // in WorldGenHelper) — the same string settings.json persists.
            static constexpr const char* NAME = "FlowFillStrategyParameters";
        private:
            Parameters params;
            substances::SubstancesData substances;

        public:
            FlowFillStrategy(const Parameters& parameters, const substances::SubstancesData& substances_data);
            ~FlowFillStrategy() override = default;

            void free() override {}

            void prepare_template(
                void* d_back_template,
                void* d_front_template,
                size_t domain_block_size) override;
        };
    }
}
