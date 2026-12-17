#pragma once
namespace particle_craft::core
{
	/*******************************************************************
	*  ALLIGN FUNCTION
	*  Alignment function
	*******************************************************************/

	constexpr int ALIGN_UP(const int value, const int alignment) {
		return ((value + alignment - 1) / alignment) * alignment;
	}

	inline size_t align_up_size(const size_t value, const size_t alignment) {
		return (value + (alignment - 1)) & ~(alignment - 1);
	}
}