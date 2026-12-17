#pragma once


namespace particle_craft::data_set::primitives {

	template<float Min, float Max>
	struct Range {
		static constexpr float MinValue = Min;
		static constexpr float MaxValue = Max;
		static constexpr float Span = MaxValue - MinValue;

		static_assert(MinValue < MaxValue, "Range: MinValue must be < MaxValue");
		static_assert(Span > 0.0f, "Range: Span must be positive");
	};

}
