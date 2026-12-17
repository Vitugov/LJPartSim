#pragma once

#include <string>
#include <spdlog/common.h>

namespace gcore::log
{
    /**
     * POD struct with logger settings
     */
    struct LoggerConfig {
        // Main parameters
        std::string logger_name = "sim_logger";
        std::string file_path = "simulation.log";

        // File rotation
        size_t max_file_size = 1024 * 1024 * 5;  // 5 MB
        size_t max_files = 1;

        // Output
        bool console_output = true;

        // Logging level
        spdlog::level::level_enum log_level = spdlog::level::info;

        // Formatting pattern
        std::string pattern = "[%Y-%m-%d %H:%M:%S.%e] [%^%l%$] %v";

        // Flush policy
        spdlog::level::level_enum flush_level = spdlog::level::err;

        /**
         * Creates the default configuration
         */
        static LoggerConfig create_default() {
#ifdef _DEBUG
            return create_debug();
#else
            // Release mode
            return create_release();
#endif
        }

        /**
         * Creates the configuration for Debug mode
         */
        static LoggerConfig create_debug() {
            LoggerConfig cfg;
            cfg.log_level = spdlog::level::trace;  // Log everything
            cfg.flush_level = spdlog::level::trace;  // Flush always
            return cfg;
        }

        /**
         * Creates the configuration for Release mode
         */
        static LoggerConfig create_release() {
            LoggerConfig cfg;
            cfg.log_level = spdlog::level::info;  // info and above only
            cfg.console_output = false;  // No console in release
            cfg.flush_level = spdlog::level::info;  // Immediate flush to disk (for long diagnostic runs)
            return cfg;
        }
    };
}
