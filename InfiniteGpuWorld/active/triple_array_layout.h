#pragma once


namespace igw::active
{
	/**
	 * Template utility for computing the layout of three arrays within a single memory block.
	 * Computes the total size and places typed pointers at their offsets.
	 */
	template<typename A, typename B, typename C>
	struct TripleArrayLayout
	{
		int capacity;

		explicit TripleArrayLayout(int cap) : capacity(cap) {}

		size_t total_bytes() const {
			return capacity * (sizeof(A) + sizeof(B) + sizeof(C));
		}

		void apply_to(char* block, A*& first, B*& second, C*& third) const {
			const size_t offset_a = 0;
			const size_t offset_b = offset_a + capacity * sizeof(A);
			const size_t offset_c = offset_b + capacity * sizeof(B);

			first = reinterpret_cast<A*>(block + offset_a);
			second = reinterpret_cast<B*>(block + offset_b);
			third = reinterpret_cast<C*>(block + offset_c);
		}
	};
}
