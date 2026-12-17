#pragma once

#include <memory>
#include <vector>
#include <spdlog/spdlog.h>
#include <spdlog/sinks/rotating_file_sink.h>
#include <spdlog/sinks/stdout_color_sinks.h>
#include "logger_settings.h"

namespace gcore::log
{
    /**
     * Factory for creating and configuring an spdlog::logger
     */
    class LoggerFactory {
    public:
        /**
         * Creates a configured logger based on the configuration
         */
        static std::shared_ptr<spdlog::logger> create(const LoggerConfig& config)
        {
            // Create sinks — THREAD-SAFE (_mt): since the sim/render decoupling,
            // logging is routinely concurrent (owner thread + API threads + the
            // storage load/save threads). See docs/decouple_impl/thread_safety_audit.md (F-1).
            std::vector<spdlog::sink_ptr> sinks;

            // 1. Rotating file sink
            auto file_sink = std::make_shared<spdlog::sinks::rotating_file_sink_mt>(
                config.file_path,
                config.max_file_size,
                config.max_files
            );
            sinks.push_back(file_sink);

            // 2. Console sink (optional)
            if (config.console_output) {
                auto console_sink = std::make_shared<spdlog::sinks::stdout_color_sink_mt>();
                sinks.push_back(console_sink);
            }

            // Create logger
            auto logger = std::make_shared<spdlog::logger>(
                config.logger_name,
                sinks.begin(),
                sinks.end()
            );

            // Apply settings
            logger->set_pattern(config.pattern);
            logger->set_level(config.log_level);
            logger->flush_on(config.flush_level);

            return logger;
        }
    };
}
