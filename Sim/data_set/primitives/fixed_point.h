#pragma once

#include <limits>
#include <cmath>
#include "cuda_runtime.h"


namespace particle_craft::data_set::primitives::detail {
	// floor in constexpr without <cmath>
	constexpr long long floorll_constexpr(double x) {
		long long i = static_cast<long long>(x);          // trunc toward 0
		return (x < static_cast<double>(i)) ? (i - 1) : i; // correction for negatives
	}
	// ties-to-even: nearest integer, .5 → to even
	constexpr long long round_even_constexpr(double x) {
		const long long f = floorll_constexpr(x);
		const double frac = x - static_cast<double>(f); // ∈ [0,1)
		// ulp for double near 1 (safe delta around 0.5)
		constexpr double eps = 1.0 / (1ull << 53);
		if (frac < 0.5 - eps) return f;
		if (frac > 0.5 + eps) return f + 1;
		// tie → to even
		return ((f & 1LL) == 0) ? f : (f + 1);
	}
}

namespace particle_craft::data_set::primitives {
	template<class RangeT, typename CodeT>
	struct FixedPointPolicy {
		static_assert(std::is_integral_v<CodeT>, "CodeT must be integral");
		using code_t = CodeT;

		// Code range from the type
		static constexpr int MIN_CODE = static_cast<int>(std::numeric_limits<code_t>::min());
		static constexpr int MAX_CODE = static_cast<int>(std::numeric_limits<code_t>::max());
		static constexpr int CODE_SPAN = (MAX_CODE - MIN_CODE); // 255 for int8_t, 65535 for int16_t, ...

		static_assert(CODE_SPAN > 0, "Unsupported code span");

		// Scale/offset: linearly map [Min..Max] -> [MIN_CODE..MAX_CODE]
		static constexpr float Scale = static_cast<float>(CODE_SPAN) / RangeT::Span;
		static constexpr float Offset = -RangeT::MinValue * Scale + static_cast<float>(MIN_CODE);
		static constexpr float InvScale = 1.0f / Scale;
		static constexpr float InvOffset = -Offset / Scale;

		static constexpr code_t make_cxpr(double x) {
			const double q = x * Scale + Offset;
			long long r = detail::round_even_constexpr(q);
			if (r < static_cast<long long>(MIN_CODE)) r = static_cast<long long>(MIN_CODE);
			if (r > static_cast<long long>(MAX_CODE)) r = static_cast<long long>(MAX_CODE);
			return static_cast<code_t>(r);
		}

		__host__ __device__ __forceinline__
			static code_t make(float f) {

#ifdef __CUDA_ARCH__
			const float q = __fmaf_rn(f, Scale, Offset);
			int r = __float2int_rn(q);
#else
			const float q = std::fma(f, Scale, Offset);
			int r = static_cast<int>(std::lrintf(q));
#endif
			// Saturate like the constexpr twin (make_cxpr): the bare cast WRAPPED
			// an out-of-range value into a valid-looking far-away code — silent
			// position corruption for anything past the range margin (L17).
			// Two compares against compile-time constants (IMNMX on GPU).
			r = (r < MIN_CODE) ? MIN_CODE : r;
			r = (r > MAX_CODE) ? MAX_CODE : r;
			return static_cast<code_t>(r);
		}

		__host__ __device__ __forceinline__
			static float to_float(code_t s) {
#ifdef __CUDA_ARCH__
			return __fmaf_rn(static_cast<float>(s), InvScale, InvOffset);
#else
			return std::fma(static_cast<float>(s), InvScale, InvOffset);
#endif
		}
	};
}
