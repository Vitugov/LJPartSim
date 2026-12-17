#pragma once

#include "gcore/log_macro.h"
#include <fstream>
#include <filesystem>


namespace igw::io_utils {

	// Read a block of data from a file. Returns false on error.
	inline bool read_bytes(std::ifstream& file, void* dst, size_t bytes, const char* context)
	{
		file.read(reinterpret_cast<char*>(dst), bytes);
		if (!file.good()) {
			LOG_ERROR("{}", context);   // caller text is DATA, not a format string
			return false;
		}
		return true;
	}

	// Write a block of data to a file. Returns false on error.
	inline bool write_bytes(std::ofstream& file, const void* src, size_t bytes, const char* context)
	{
		file.write(reinterpret_cast<const char*>(src), bytes);
		if (!file.good()) {
			LOG_ERROR("{}", context);   // caller text is DATA, not a format string
			return false;
		}
		return true;
	}

	// Open a file for reading. Returns false on error.
	inline bool open_for_read(std::ifstream& file, const std::filesystem::path& path, const char* context)
	{
		file.open(path, std::ios::binary);
		if (!file.is_open()) {
			LOG_ERROR("{}", context);   // caller text is DATA, not a format string
			return false;
		}
		return true;
	}

	// Open a file for writing. Returns false on error.
	inline bool open_for_write(std::ofstream& file, const std::filesystem::path& path, const char* context)
	{
		file.open(path, std::ios::binary);
		if (!file.is_open()) {
			LOG_ERROR("{}", context);   // caller text is DATA, not a format string
			return false;
		}
		return true;
	}

	// Create the directory if it does not exist. Returns false on error.
	inline bool ensure_directory(const std::filesystem::path& dir, const char* context)
	{
		if (!std::filesystem::exists(dir)) {
			std::error_code ec;
			std::filesystem::create_directories(dir, ec);
			if (ec) {
				LOG_ERROR("{}", context);   // caller text is DATA, not a format string
				return false;
			}
		}
		return true;
	}
}
