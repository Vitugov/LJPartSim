#pragma once


namespace particle_craft::kernel_launcher {

    // "One thread = one element" traversal. Launches as many blocks
    // as needed to cover all work_size elements
    struct PerElementTraversal {
        static constexpr int CALCULATE_BLOCKS_COUNT(
            const int work_size,
            const int block_size)
    	{
            return (work_size + block_size - 1) / block_size;
        }
    };

    // stride traversal of elements within a single block
    struct StrideTraversal {
        static constexpr int CALCULATE_BLOCKS_COUNT(
            [[maybe_unused]] const int work_size,
            [[maybe_unused]] const int block_size)
    	{
            return 1;
        }
    };

}
