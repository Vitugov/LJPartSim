#pragma once

#include <atomic>
#include <memory>
#include <stdexcept>
#include <spdlog/spdlog.h>
#include "logger_settings.h"
#include "logger_factory.h"

namespace gcore::log
{
	/**
	 * RAII wrapper for managing the logger lifetime
	 * Automatically registers itself globally on creation
	 *
	 * THREADING MODEL: multi-threaded (since the sim/render decoupling).
	 * - Thread-safe sinks (_mt) are used: logging happens concurrently from the
	 *   owner thread, the API threads and the storage load/save threads.
	 * - The ambient-logger slot is an atomic (L13/8c): current_logger() is read
	 *   from any thread while the session tears down on the main thread.
	 * - The SESSION lifetime is still single-threaded: create/destroy on the
	 *   main thread only (Initialize/Shutdown, under the API guard).
	 *
	 * LIFETIME: Only one instance allowed per process
	 * - Creating a second session throws std::logic_error (checked BEFORE any
	 *   sink is constructed — a rejected session must not touch the log file)
	 * - The destructor automatically performs flush and uninstall
	 */
	class LogSession {
	private:
		std::shared_ptr<spdlog::logger> logger_;

		// Global ambient logger (for macros). Header-only: C++17 inline static.
		inline static std::atomic<spdlog::logger*> s_ambient_logger_{ nullptr };

	public:
		/**
		 * Creates a logging session with the given configuration
		 * Automatically registers the logger globally
		 *
		 * @param config Logger configuration
		 * @throws std::logic_error if a LogSession already exists
		 */
		explicit LogSession(const LoggerConfig& config)
		{
			// Uniqueness check FIRST (8c): only one session per process, and a
			// rejected second session must not construct sinks (file rotation /
			// truncation side effects) before failing.
			if (s_ambient_logger_.load(std::memory_order_acquire) != nullptr) {
				throw std::logic_error(
					"LogSession already exists! Only one instance allowed per process."
				);
			}

			logger_ = LoggerFactory::create(config);

			// Set the global spdlog error handler
			spdlog::set_error_handler([](const std::string& msg) {
				// Fallback: write to stderr if the logger broke
				fprintf(stderr, "[SPDLOG ERROR] %s\n", msg.c_str());
			});

			// Register the logger globally
			s_ambient_logger_.store(logger_.get(), std::memory_order_release);
		}

		/**
		 * Destructor: detach → flush → release
		 * 1. Nulls out the ambient logger (prevents new logs)
		 * 2. Performs flush (writes out the buffers)
		 * 3. Releases ownership of the logger
		 */
		~LogSession() noexcept
		{
			try {
				// 1. First disable the ambient logger (prevent new logs)
				s_ambient_logger_.store(nullptr, std::memory_order_release);

				// 2. Then flush (while logger_ is still alive)
				if (logger_) {
					logger_->flush();
				}
			}
			catch (...) {
				// Suppress all exceptions in the destructor
			}
		}

		// Forbid copying and moving
		LogSession(const LogSession&) = delete;
		LogSession& operator=(const LogSession&) = delete;
		LogSession(LogSession&&) = delete;
		LogSession& operator=(LogSession&&) = delete;

		/**
		 * Get the current ambient logger (for use in macros)
		 * Returns nullptr if no LogSession has been created or it has already been destroyed
		 *
		 * @return Pointer to the logger or nullptr
		 */
		static spdlog::logger* current_logger()
		{
			return s_ambient_logger_.load(std::memory_order_acquire);
		}
	};
}
