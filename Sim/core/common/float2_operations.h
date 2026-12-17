#pragma once

#include <cuda_runtime.h>


namespace particle_craft
{
    // Addition
    __host__ __device__ __forceinline__
        float2 operator+(const float2& a, const float2& b) {
        return make_float2(a.x + b.x, a.y + b.y);
    }

    // Subtraction
    __host__ __device__ __forceinline__
        float2 operator-(const float2& a, const float2& b) {
        return make_float2(a.x - b.x, a.y - b.y);
    }

    // Multiplication by scalar (right)
    __host__ __device__ __forceinline__
        float2 operator*(const float2& v, const float s) {
        return make_float2(v.x * s, v.y * s);
    }

    // Multiplication by scalar (left)
    __host__ __device__ __forceinline__
        float2 operator*(const float s, const float2& v) {
        return make_float2(v.x * s, v.y * s);
    }

    // Division by scalar
    __host__ __device__ __forceinline__
        float2 operator/(const float2& v, const float s) {
        return make_float2(v.x / s, v.y / s);
    }

    // Unary minus
    __host__ __device__ __forceinline__
        float2 operator-(const float2& v) {
        return make_float2(-v.x, -v.y);
    }

    // Compound assignment +=
    __host__ __device__ __forceinline__
        float2& operator+=(float2& a, const float2& b) {
        a.x += b.x;
        a.y += b.y;
        return a;
    }

    // Compound assignment -=
    __host__ __device__ __forceinline__
        float2& operator-=(float2& a, const float2& b) {
        a.x -= b.x;
        a.y -= b.y;
        return a;
    }

    // Compound assignment *=
    __host__ __device__ __forceinline__
        float2& operator*=(float2& v, const float s) {
        v.x *= s;
        v.y *= s;
        return v;
    }

    // Compound assignment /=
    __host__ __device__ __forceinline__
        float2& operator/=(float2& v, const float s) {
        v.x /= s;
        v.y /= s;
        return v;
    }
}
