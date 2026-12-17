#pragma once

#include "orchestration/init/i_lookup_job.h"
#include "orchestration/init/lookup_job.h"
#include "core/common/device_block.h"
#include "gcore/cuda_utils.h"
#include "core/common/align_up.h"
#include "core/common/device_span.h"
#include <vector>
#include <memory>
#include <cstring>

namespace particle_craft::lookup {

    class DeviceBlockAssembler {
    public:
        static DeviceBlock build_and_upload(
            const size_t alignment,
            std::vector<std::unique_ptr<ILookupJob>> jobs)
        {
            const size_t jobs_count = jobs.size();

            // Pass A: compute offsets
            std::vector<size_t> offsets(jobs_count + 1, 0);
            for (size_t i = 0; i < jobs_count; ++i) {
                const size_t byte_size = jobs[i]->run_builder_and_get_byte_size();
                const size_t padded_size = core::align_up_size(byte_size, alignment);
                offsets[i + 1] = offsets[i] + padded_size;
            }

            const size_t total_bytes = offsets.back();
            if (total_bytes == 0) {
                return DeviceBlock{};
            }

            // Allocate host and device blocks (DeviceBlock is RAII)
            std::vector<unsigned char> host_block(total_bytes, 0);
            DeviceBlock device_block(total_bytes);

            // Pass B: copy and bind sections
            const auto device_base = static_cast<unsigned char*>(device_block.device_ptr);
            for (size_t i = 0; i < jobs_count; ++i) {
                void* host_destination = host_block.data() + offsets[i];
                void* device_destination = device_base + offsets[i];
                jobs[i]->copy_and_bind(host_destination, device_destination);
            }

            // Single H2D copy
            ::gcore::cuda_utils::copyHostToDevice(
                device_block.device_ptr,
                host_block.data(),
                host_block.size()
            );

            return device_block;
        }
    };
}
