#pragma once

#include "orchestration/init/i_lookup_job.h"
#include "core/common/device_span.h"
#include <memory>


namespace particle_craft::lookup {

    template<class Builder>
    class LookupJob final : public ILookupJob {
    public:
        using ValueType = typename Builder::ValueType;
        using ArgType = typename Builder::ArgType;
        using ArgPtr = std::shared_ptr<const ArgType>;

        explicit LookupJob(core::common::DeviceSpan<ValueType>& output_span, ArgPtr arguments)
            : output(output_span)
            , arguments(std::move(arguments)) {
        }

        [[nodiscard]] size_t run_builder_and_get_byte_size() override {
            data = Builder::build(*arguments);
            return sizeof(ValueType);
        }

        void copy_and_bind(void* host_destination, void* device_destination) override {
            std::memcpy(host_destination, &data, sizeof(ValueType));

            output.ptr = reinterpret_cast<const ValueType*>(device_destination);
            output.len = 1;
        }

    private:
        core::common::DeviceSpan<ValueType>& output;
        const ArgPtr arguments;
        ValueType data;
    };
}

