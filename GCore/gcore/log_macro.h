#pragma once

#include "log_session.h"

// ========== Macros for convenient logging ==========
// The format string + args are forwarded to spdlog LAZILY: nothing is
// evaluated when no logger is installed, and level filtering happens inside
// spdlog — do NOT pre-format at the call site (no std::format(...) arguments).
// NOTE: ##__VA_ARGS__ stays (not __VA_OPT__): MSVC without /Zc:preprocessor
// and the nvcc host pass both reject __VA_OPT__ in this toolchain mix.

#define LOG_MESSAGE(format, ...) \
    do { \
        if (auto* logger = ::gcore::log::LogSession::current_logger()) { \
            logger->info(format, ##__VA_ARGS__); \
        } \
    } while(0)

#define LOG_ERROR(format, ...) \
    do { \
        if (auto* logger = ::gcore::log::LogSession::current_logger()) { \
            logger->error(format, ##__VA_ARGS__); \
        } \
    } while(0)

#define LOG_WARNING(format, ...) \
    do { \
        if (auto* logger = ::gcore::log::LogSession::current_logger()) { \
            logger->warn(format, ##__VA_ARGS__); \
        } \
    } while(0)

#define LOG_DEBUG(format, ...) \
    do { \
        if (auto* logger = ::gcore::log::LogSession::current_logger()) { \
            logger->debug(format, ##__VA_ARGS__); \
        } \
    } while(0)
