#pragma once

#include "orchestration/init/i_lookup_job.h"
#include "core/common/device_span.h"
#include <memory>
#include <vector>
#include <cstring>


namespace particle_craft::lookup {

	// A RUNTIME-SIZED lookup job: the builder returns a std::vector<T> (one
	// element per catalog entry, any length), the job packs it into the
	// shared device block and binds the caller's DeviceSpan to {ptr, len}.
	// The fixed-size LookupJob keeps serving the struct-valued lookups.
	template<class Builder>
	class ArrayLookupJob final : public ILookupJob {
	public:
		using ElementType = typename Builder::ElementType;
		using ArgType = typename Builder::ArgType;
		using ArgPtr = std::shared_ptr<const ArgType>;

		explicit ArrayLookupJob(core::common::DeviceSpan<ElementType>& output_span, ArgPtr arguments)
			: output(output_span)
			, arguments(std::move(arguments)) {
		}

		[[nodiscard]] size_t run_builder_and_get_byte_size() override {
			data = Builder::build(*arguments);
			return data.size() * sizeof(ElementType);
		}

		void copy_and_bind(void* host_destination, void* device_destination) override {
			if (!data.empty()) {
				std::memcpy(host_destination, data.data(), data.size() * sizeof(ElementType));
			}
			output.ptr = reinterpret_cast<const ElementType*>(device_destination);
			output.len = static_cast<int>(data.size());
		}

	private:
		core::common::DeviceSpan<ElementType>& output;
		const ArgPtr arguments;
		std::vector<ElementType> data;
	};
}
