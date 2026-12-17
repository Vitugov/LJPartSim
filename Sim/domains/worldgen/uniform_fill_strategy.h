#pragma once

#include "storage/domain_content_provider.h"
#include "shared_structures.h"
#include "core/substances/substances_data.h"


namespace particle_craft::domains_management {
    using UniformFillStrategyParameters = core::shared::UniformFillStrategyParameters;

    namespace storage
    {
        class UniformFillStrategy : public igw::storage::DomainContentProvider {
        public:
            using Parameters = UniformFillStrategyParameters;
            // Factory key. Must equal the C# params type name (typeof(T).Name
            // in WorldGenHelper) — the same string settings.json persists.
            static constexpr const char* NAME = "UniformFillStrategyParameters";
        private:
            Parameters params;
            substances::SubstancesData substances;

        public:
            // Parameterized constructor
            UniformFillStrategy(const Parameters& parameters, const substances::SubstancesData& substances_data);
            ~UniformFillStrategy() override = default;

            // The strategy does not own any GPU resources
            void free() override {}

            void prepare_template(
                void* d_back_template,
                void* d_front_template,
                size_t domain_block_size) override;
        };
    }
}
