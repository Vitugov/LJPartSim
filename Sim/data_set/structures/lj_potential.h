#pragma once

#include <cuda_fp16.h>
#include "data_set/structures/base_types_declaration.h"

namespace particle_craft::data_set
{
	struct LJPotential {
	private:
		eps_24_sqrt_t   eps_24_sqrt;   // __half
		sigma_half_t    sigma_half;    // Scalar<FixedPointPolicy<...>> - has .to_float()
		lambda_t        lambda;        // ExpIndexCounter - has .get_index()

		// ─────────────────────────────────────────────
		// Getters
		// ─────────────────────────────────────────────
	public:
		LJPotential(float eps_24_sqrt_val = 0.0f, float sigma_half_val = 0.0f, lambda_t lambda_val = lambda_t())
			: eps_24_sqrt(__float2half(eps_24_sqrt_val))
			, sigma_half(sigma_half_val)
			, lambda(lambda_val)
		{
		}

		__host__ __device__ __forceinline__
			float get_eps_24_sqrt() const {
			return __half2float(eps_24_sqrt);
		}

		__host__ __device__ __forceinline__
			float get_sigma_half() const {
			return sigma_half.to_float();
		}

		__host__ __device__ __forceinline__
			sigma_half_t get_sigma_half_raw() const {
			return sigma_half;
		}

		__host__ __device__ __forceinline__
			float get_lambda() const {
			return lambda.get_index();
		}

		// ─────────────────────────────────────────────
		// Setters
		// ─────────────────────────────────────────────

		__host__ __device__ __forceinline__
			void set_eps_24_sqrt(float value) {
			eps_24_sqrt = __float2half(value);
		}

		__host__ __device__ __forceinline__
			void set_sigma_half(float value) {
			sigma_half = sigma_half_t(value);
		}

		__host__ __device__ __forceinline__
			void set_eps_24_sqrt(eps_24_sqrt_t value) {
			eps_24_sqrt = value;
		}

		__host__ __device__ __forceinline__
			void set_sigma_half(sigma_half_t value) {
			sigma_half = value;
		}

		__host__ __device__ __forceinline__
			void set_lambda(const lambda_t& value) {
			lambda = value;
		}
	};
}
