#pragma once

#include <cstddef>

namespace particle_craft::core::log
{
    /**
     * GPU log configuration
     */
    struct GpuLogConfig {
        // Buffer size (number of entries)
        size_t capacity = 256 * 1024;  // 256K entries (8 MB at 32 bytes)

        /**
         * Creates the default configuration
         */
        static GpuLogConfig create_default() {
            return GpuLogConfig{};
        }
    };

}
