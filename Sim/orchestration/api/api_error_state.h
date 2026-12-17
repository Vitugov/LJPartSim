#pragma once

#include <cstring>
#include <mutex>
#include <string>


namespace particle_craft::core
{
	// Sticky last-error state for the DLL boundary. Set from any thread (the API
	// guard, the owner loop, the load/save thread roots) when an exception is
	// caught; read by the client via SimAPI_GetLastError. Codes: > 0 = cudaError_t,
	// -1 = non-CUDA exception, 0 = no error recorded.
	class ApiErrorState {
	public:
		static ApiErrorState& instance() {
			static ApiErrorState state;
			return state;
		}

		void set(int code, const std::string& message) {
			std::lock_guard<std::mutex> lock(m_mutex);
			m_code = code;
			m_message = message;
		}

		void clear() {
			std::lock_guard<std::mutex> lock(m_mutex);
			m_code = 0;
			m_message.clear();
		}

		// Returns the code; copies the message (null-terminated, truncated to
		// buf_size) when a buffer is provided.
		int get(char* buf, int buf_size) const {
			std::lock_guard<std::mutex> lock(m_mutex);
			if (buf != nullptr && buf_size > 0) {
				const int n = static_cast<int>(m_message.size());
				const int copy = (n < buf_size - 1) ? n : buf_size - 1;
				if (copy > 0) {
					std::memcpy(buf, m_message.data(), static_cast<size_t>(copy));
				}
				buf[copy] = '\0';
			}
			return m_code;
		}

	private:
		ApiErrorState() = default;
		mutable std::mutex m_mutex;
		int m_code = 0;
		std::string m_message;
	};
}
