#pragma once

#include "orchestration/init/i_lookup_job.h"
#include "orchestration/init/lookup_job.h"
#include "orchestration/init/array_lookup_job.h"
#include "core/common/device_block.h"
#include "core/common/device_block_assembler.h"
#include "orchestration/init/lookup_builder_concept.h"
#include <vector>
#include <memory>
#include <stdexcept>


namespace particle_craft::lookup {

    class LookupManager {
    public:
        explicit LookupManager(const size_t alignment = 256)
            : alignment(alignment) {
        }

        template<class Builder>
            requires LookupBuilderConcept<Builder>
        void register_builder(core::common::DeviceSpan<
            typename Builder::ValueType>& output_span,
            const std::shared_ptr<const typename Builder::ArgType>& arguments)
    	{
            jobs.emplace_back(new LookupJob<Builder>(output_span, arguments));
        }

        template<class Builder>
        void register_builder(core::common::DeviceSpan<typename Builder::ValueType>& output_span,
            const typename Builder::ArgType& arguments)
    	{
            register_builder<Builder>(
                output_span,
                std::make_shared<const typename Builder::ArgType>(arguments));
        }

        // Runtime-sized tables (CatalogTables spans): the vector's length
        // becomes the span's len — no TYPES_LIMIT reservation anywhere.
        template<class Builder>
            requires ArrayLookupBuilderConcept<Builder>
        void register_array_builder(core::common::DeviceSpan<
            typename Builder::ElementType>& output_span,
            const std::shared_ptr<const typename Builder::ArgType>& arguments)
    	{
            jobs.emplace_back(new ArrayLookupJob<Builder>(output_span, arguments));
        }

        void build() {
            // One-shot: build_and_upload consumes the job list — a second call
            // would assemble an EMPTY block and replace the live one, leaving
            // every registered span dangling.
            if (m_built) {
                throw std::logic_error("LookupManager::build() called twice — "
                                       "the job list was consumed by the first build");
            }
            device_block = DeviceBlockAssembler::build_and_upload(alignment, std::move(jobs));
            m_built = true;
        }

    private:
        size_t alignment;
        std::vector<std::unique_ptr<ILookupJob>> jobs;
        DeviceBlock device_block;
        bool m_built = false;
    };

}
