#pragma once

#include <cuda_runtime.h>
#include "core/configs/domains_config.h"

namespace particle_craft::core::operations
{
	namespace dom = config::domains;

	// ============================================================================
	//  BoundsOps<Columns, Rows, AdditionalLayers>
	//
	//  Spatial grid bounds + check/reflection methods.
	//  Parameterized the same way as SpatialGrid.
	//
	//  All key values are computed in double from domains_config,
	//  then cast to float. This guarantees bit-exact determinism
	//  regardless of the LEFT/BOTTOM values.
	//
	//  Bounds = domain ± AdditionalLayers * chunk_size.
	//  When AL=0 they coincide with the domain.
	//
	//  Constants: LEFT, BOTTOM, RIGHT, TOP, CENTER_X/Y, WIDTH_HALF/HEIGHT_HALF.
	//  Methods:   is_outside, get_direction, apply_reflections, slight_inner_move.
	//
	//  Stateless, all methods static.
	//  Available via the SpatialOps::Bounds using-alias.
	// ============================================================================

	template<int Columns, int Rows, int AdditionalLayers = 0>
	struct BoundsOps {
	private:
		// Chunk size in double (source of truth)
		static constexpr double CHUNK_W_D = dom::WIDTH  / Columns;
		static constexpr double CHUNK_H_D = dom::HEIGHT / Rows;

		// Bounds in double
		static constexpr double LEFT_D         = dom::LEFT   - AdditionalLayers * CHUNK_W_D;
		static constexpr double BOTTOM_D       = dom::BOTTOM - AdditionalLayers * CHUNK_H_D;
		static constexpr double RIGHT_D        = dom::LEFT   + dom::WIDTH  + AdditionalLayers * CHUNK_W_D;
		static constexpr double TOP_D          = dom::BOTTOM + dom::HEIGHT + AdditionalLayers * CHUNK_H_D;

		// Derived values in double
		static constexpr double CENTER_X_D     = 0.5 * (LEFT_D + RIGHT_D);
		static constexpr double CENTER_Y_D     = 0.5 * (BOTTOM_D + TOP_D);
		static constexpr double WIDTH_HALF_D   = 0.5 * (RIGHT_D - LEFT_D);
		static constexpr double HEIGHT_HALF_D  = 0.5 * (TOP_D - BOTTOM_D);

	public:
		// Public float constants (for the GPU)
		static constexpr float LEFT         = static_cast<float>(LEFT_D);
		static constexpr float BOTTOM       = static_cast<float>(BOTTOM_D);
		static constexpr float RIGHT        = static_cast<float>(RIGHT_D);
		static constexpr float TOP          = static_cast<float>(TOP_D);

		static constexpr float CENTER_X     = static_cast<float>(CENTER_X_D);
		static constexpr float CENTER_Y     = static_cast<float>(CENTER_Y_D);
		static constexpr float WIDTH_HALF   = static_cast<float>(WIDTH_HALF_D);
		static constexpr float HEIGHT_HALF  = static_cast<float>(HEIGHT_HALF_D);

		// ====================================================================
		// Consistency asserts (double precision cross-checks)
		// ====================================================================
		static_assert(2.0 * WIDTH_HALF_D  == RIGHT_D - LEFT_D,    "2 * WIDTH_HALF must equal width");
		static_assert(2.0 * HEIGHT_HALF_D == TOP_D - BOTTOM_D,    "2 * HEIGHT_HALF must equal height");
		static_assert(RIGHT_D - LEFT_D    == (Columns + 2 * AdditionalLayers) * CHUNK_W_D,
		              "RIGHT - LEFT must equal total grid width");
		static_assert(TOP_D - BOTTOM_D    == (Rows + 2 * AdditionalLayers) * CHUNK_H_D,
		              "TOP - BOTTOM must equal total grid height");
		static_assert(CENTER_X_D - LEFT_D == WIDTH_HALF_D,        "CENTER_X - LEFT must equal WIDTH_HALF");
		static_assert(CENTER_Y_D - BOTTOM_D == HEIGHT_HALF_D,     "CENTER_Y - BOTTOM must equal HEIGHT_HALF");

		// ====================================================================
		// Boundary predicates
		// ====================================================================
		__host__ __device__ __forceinline__ static bool out_left  (const float2 p) { return p.x <  LEFT;   }
		__host__ __device__ __forceinline__ static bool out_right (const float2 p) { return p.x >= RIGHT;  }
		__host__ __device__ __forceinline__ static bool out_bottom(const float2 p) { return p.y <  BOTTOM; }
		__host__ __device__ __forceinline__ static bool out_top   (const float2 p) { return p.y >= TOP;    }

		// Check whether an AABB intersects the domain bounds
		__host__ __device__ __forceinline__
		static bool intersects_rect(float left, float bottom, float right, float top) {
			return right >= LEFT && left < RIGHT && top >= BOTTOM && bottom < TOP;
		}

		// ====================================================================
		// Composite queries
		// ====================================================================

		// Check whether the point is out of bounds
		__host__ __device__ __forceinline__
		static bool is_outside(const float2 pos) {
			return out_left(pos) || out_right(pos) || out_bottom(pos) || out_top(pos);
		}

		// Out-of-bounds direction: {-1, 0, +1} along each axis
		// Returns {0, 0} if the point is inside
		__host__ __device__ __forceinline__
		static char2 get_direction(const float2 pos) {
			const int sx = static_cast<int>(out_right(pos)) - static_cast<int>(out_left(pos));
			const int sy = static_cast<int>(out_top(pos))   - static_cast<int>(out_bottom(pos));
			return make_char2(static_cast<signed char>(sx), static_cast<signed char>(sy));
		}

		// Reflection off the bounds: mirrors the position and inverts the velocity.
		// UNUSED/LEGACY: the reflection kernel was removed in 0abd213 (closed
		// world bounces off the frozen skin; open world vanishes the molecule).
		__host__ __device__ __forceinline__
		static void apply_reflections(float2& pos, float2& vel) {
			const char2 dir = get_direction(pos);
			if (dir.x) {
				const float bx = CENTER_X + static_cast<float>(dir.x) * WIDTH_HALF;
				pos.x = 2.0f * bx - pos.x;
				vel.x = -vel.x;
			}
			if (dir.y) {
				const float by = CENTER_Y + static_cast<float>(dir.y) * HEIGHT_HALF;
				pos.y = 2.0f * by - pos.y;
				vel.y = -vel.y;
			}
		}

		// Minimal shift of the position inward (nextafter toward the center)
		__device__ __forceinline__
		static float2 slight_inner_move(const float2 pos) {
			return make_float2(
				nextafterf(pos.x, CENTER_X),
				nextafterf(pos.y, CENTER_Y)
			);
		}

		// Hard clamp of the position into [LEFT, RIGHT) x [BOTTOM, TOP)
		__host__ __device__ __forceinline__
		static void clamp_position(float2& pos) {
			if (out_left(pos))   pos.x = LEFT;
			if (out_bottom(pos)) pos.y = BOTTOM;
			if (out_right(pos))  pos.x = nextafterf(RIGHT, LEFT);
			if (out_top(pos))    pos.y = nextafterf(TOP, BOTTOM);
		}
	};

	// ============================================================================
	//  MakeBoundsOps<WinGridConfig> — wrapper for creating BoundsOps from a config
	//
	//  Translates WinGridConfig<AL> → BoundsOps<Columns, Rows, AL>,
	//  extracting Columns/Rows from Config::DomGrid.
	// ============================================================================

	template<typename Config>
	using MakeBoundsOps = BoundsOps<
		Config::DomGrid::COLUMNS,
		Config::DomGrid::ROWS,
		Config::ADDITIONAL_LAYERS
	>;
}
