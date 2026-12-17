#pragma once

namespace particle_craft::core::common
{
    // Non-owning VIEW of device memory (pointer + element count). The owning
    // side is gcore::d_array (array) / gcore::d_pointer (single box) /
    // DeviceBlock (raw packed block).
    template<class T>
    struct DeviceSpan {
        const T* __restrict ptr = nullptr;
        int len = 0;
    };
}
