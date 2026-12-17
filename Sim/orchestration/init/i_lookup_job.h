#pragma once

#include <cstddef>

namespace particle_craft::lookup {

    struct ILookupJob {
        virtual ~ILookupJob() = default;
		ILookupJob() = default;
        ILookupJob(const ILookupJob&) = delete;
        ILookupJob& operator=(const ILookupJob&) = delete;
        ILookupJob(ILookupJob&&) = delete;
        ILookupJob& operator=(ILookupJob&&) = delete;

        [[nodiscard]] virtual size_t run_builder_and_get_byte_size() = 0;

        virtual void copy_and_bind(void* host_destination, void* device_destination) = 0;
    };

}
