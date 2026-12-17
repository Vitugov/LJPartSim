#include "domains/worldgen/uniform_fill_strategy.h"
#include "domains/worldgen/uniform_domain_particle_filler.h"
#include "data_set/structures/domain.h"


namespace particle_craft::domains_management::storage {
    UniformFillStrategy::UniformFillStrategy(const Parameters& parameters,
                                             const substances::SubstancesData& substances_data)
        : params(parameters)
        , substances(substances_data)
    {
    }

    void UniformFillStrategy::prepare_template(
        void* d_back_template,
        void* d_front_template,
        size_t domain_block_size)
    {
        // Fill the front template with particles
        auto* front = static_cast<data_set::Domain*>(d_front_template);
        UniformDomainParticleFiller::fill_domain(front, params, substances);
    }
}
