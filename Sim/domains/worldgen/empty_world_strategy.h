// empty_world_strategy.h

#pragma once

#include "storage/domain_content_provider.h"
#include "shared_structures.h"
#include "core/substances/substances_data.h"


namespace particle_craft::domains_management {
    using EmptyStrategyParameters = core::shared::EmptyStrategyParameters;

    namespace storage
    {
        class EmptyWorldStrategy : public igw::storage::DomainContentProvider {
        public:
            using Parameters = EmptyStrategyParameters;
            // Factory key. Must equal the C# params type name (typeof(T).Name
            // in WorldGenHelper) — the same string settings.json persists.
            static constexpr const char* NAME = "EmptyStrategyParameters";
            EmptyWorldStrategy(const Parameters& params, const substances::SubstancesData&) {}
            ~EmptyWorldStrategy() override = default;

            void free() override {}

            void prepare_template(
                void* d_back_template,
                void* d_front_template,
                size_t domain_block_size) override
            {
                // Empty world — templates stay zeroed
            }
        };
    }
}
