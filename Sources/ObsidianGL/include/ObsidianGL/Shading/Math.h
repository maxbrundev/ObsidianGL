#pragma once

#include <cmath>
#include <cstdint>

#include "ObsidianGL/API/SIMDConfig.h"

#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>

namespace ObsidianGL::Shading
{
	struct Float8
	{
		__m256 Value;

		Float8() = default;

		Float8(float p_scalar) : Value(_mm256_set1_ps(p_scalar)) {}

		Float8(__m256 p_value) : Value(p_value) {}
	};

	inline Float8 operator+(Float8 p_a, Float8 p_b) { return _mm256_add_ps(p_a.Value, p_b.Value); }

	inline Float8 operator-(Float8 p_a, Float8 p_b) { return _mm256_sub_ps(p_a.Value, p_b.Value); }

	inline Float8 operator*(Float8 p_a, Float8 p_b) { return _mm256_mul_ps(p_a.Value, p_b.Value); }

	inline Float8 operator/(Float8 p_a, Float8 p_b) { return _mm256_div_ps(p_a.Value, p_b.Value); }

	inline Float8 operator-(Float8 p_a) { return _mm256_sub_ps(_mm256_setzero_ps(), p_a.Value); }

	inline Float8& operator+=(Float8& p_a, Float8 p_b) { p_a.Value = _mm256_add_ps(p_a.Value, p_b.Value); return p_a; }

	inline Float8& operator-=(Float8& p_a, Float8 p_b) { p_a.Value = _mm256_sub_ps(p_a.Value, p_b.Value); return p_a; }

	inline Float8& operator*=(Float8& p_a, Float8 p_b) { p_a.Value = _mm256_mul_ps(p_a.Value, p_b.Value); return p_a; }

	inline float Min(float p_a, float p_b) { return p_a < p_b ? p_a : p_b; }

	inline float Max(float p_a, float p_b) { return p_a > p_b ? p_a : p_b; }

	inline float Sqrt(float p_x) { return std::sqrt(p_x); }

	inline float Abs(float p_x) { return std::fabs(p_x); }

	inline float Floor(float p_x) { return std::floor(p_x); }

	inline float Pow(float p_base, float p_exp) { return std::pow(p_base, p_exp); }

	inline float Step(float p_edge, float p_x) { return p_x >= p_edge ? 1.0f : 0.0f; }

	inline Float8 Min(Float8 p_a, Float8 p_b) { return _mm256_min_ps(p_a.Value, p_b.Value); }

	inline Float8 Max(Float8 p_a, Float8 p_b) { return _mm256_max_ps(p_a.Value, p_b.Value); }

	inline Float8 Sqrt(Float8 p_x) { return _mm256_sqrt_ps(p_x.Value); }

	inline Float8 Abs(Float8 p_x) { return _mm256_andnot_ps(_mm256_set1_ps(-0.0f), p_x.Value); }

	inline Float8 Floor(Float8 p_x) { return _mm256_floor_ps(p_x.Value); }

	inline Float8 Step(float p_edge, Float8 p_x) { return _mm256_and_ps(_mm256_cmp_ps(p_x.Value, _mm256_set1_ps(p_edge), _CMP_GE_OQ), _mm256_set1_ps(1.0f)); }

	inline Float8 Pow(Float8 p_base, Float8 p_exp)
	{
		alignas(32) float base[8];
		alignas(32) float exponent[8];
		alignas(32) float result[8];

		_mm256_store_ps(base, p_base.Value);
		_mm256_store_ps(exponent, p_exp.Value);

		for (int i = 0; i < 8; ++i)
		{
			result[i] = std::pow(base[i], exponent[i]);
		}

		return _mm256_load_ps(result);
	}

	struct Float4
	{
		__m128 Value;

		Float4() = default;

		Float4(float p_scalar) : Value(_mm_set1_ps(p_scalar)) {}

		Float4(__m128 p_value) : Value(p_value) {}
	};

	inline Float4 operator+(Float4 p_a, Float4 p_b) { return _mm_add_ps(p_a.Value, p_b.Value); }

	inline Float4 operator-(Float4 p_a, Float4 p_b) { return _mm_sub_ps(p_a.Value, p_b.Value); }

	inline Float4 operator*(Float4 p_a, Float4 p_b) { return _mm_mul_ps(p_a.Value, p_b.Value); }

	inline Float4 operator/(Float4 p_a, Float4 p_b) { return _mm_div_ps(p_a.Value, p_b.Value); }

	inline Float4 operator-(Float4 p_a) { return _mm_sub_ps(_mm_setzero_ps(), p_a.Value); }

	inline Float4& operator+=(Float4& p_a, Float4 p_b) { p_a.Value = _mm_add_ps(p_a.Value, p_b.Value); return p_a; }

	inline Float4& operator-=(Float4& p_a, Float4 p_b) { p_a.Value = _mm_sub_ps(p_a.Value, p_b.Value); return p_a; }

	inline Float4& operator*=(Float4& p_a, Float4 p_b) { p_a.Value = _mm_mul_ps(p_a.Value, p_b.Value); return p_a; }

	inline Float4 Min(Float4 p_a, Float4 p_b) { return _mm_min_ps(p_a.Value, p_b.Value); }

	inline Float4 Max(Float4 p_a, Float4 p_b) { return _mm_max_ps(p_a.Value, p_b.Value); }

	inline Float4 Sqrt(Float4 p_x) { return _mm_sqrt_ps(p_x.Value); }

	inline Float4 Abs(Float4 p_x) { return _mm_andnot_ps(_mm_set1_ps(-0.0f), p_x.Value); }

	inline Float4 Step(float p_edge, Float4 p_x) { return _mm_and_ps(_mm_cmpge_ps(p_x.Value, _mm_set1_ps(p_edge)), _mm_set1_ps(1.0f)); }

	inline Float4 Floor(Float4 p_x)
	{
		alignas(16) float values[4];
		_mm_store_ps(values, p_x.Value);

		for (int i = 0; i < 4; ++i)
		{
			values[i] = std::floor(values[i]);
		}

		return _mm_load_ps(values);
	}

	inline Float4 Pow(Float4 p_base, Float4 p_exp)
	{
		alignas(16) float base[4];
		alignas(16) float exponent[4];
		alignas(16) float result[4];

		_mm_store_ps(base, p_base.Value);
		_mm_store_ps(exponent, p_exp.Value);

		for (int i = 0; i < 4; ++i)
		{
			result[i] = std::pow(base[i], exponent[i]);
		}

		return _mm_load_ps(result);
	}

#if defined(OBSIDIAN_USE_AVX2)
	using WideFloat = Float8;
	inline constexpr uint32_t WIDE_LANES = 8;
#elif defined(OBSIDIAN_USE_SSE41) || defined(OBSIDIAN_USE_SSE)
	using WideFloat = Float4;
	inline constexpr uint32_t WIDE_LANES = 4;
#else
	using WideFloat = float;
	inline constexpr uint32_t WIDE_LANES = 1;
#endif

	template<typename T>
	T Clamp(T p_x, T p_lo, T p_hi) { return Min(Max(p_x, p_lo), p_hi); }

	template<typename T>
	T Saturate(T p_x) { return Clamp(p_x, T(0.0f), T(1.0f)); }

	template<typename T>
	T Mix(T p_a, T p_b, T p_t) { return p_a + (p_b - p_a) * p_t; }

	template<typename T>
	T AlphaClip(T p_alpha, float p_threshold) { return Mix(T(-1.0f), p_alpha, Step(p_threshold, p_alpha)); }

	template<typename T>
	struct Vec2
	{
		using Scalar = T;

		T X, Y;

		Vec2() = default;

		Vec2(T p_x, T p_y) : X(p_x), Y(p_y) {}

		explicit Vec2(T p_scalar) : X(p_scalar), Y(p_scalar) {}

		Vec2(const glm::vec2& p_value) : X(T(p_value.x)), Y(T(p_value.y)) {}
	};

	template<typename T>
	struct Vec3
	{
		using Scalar = T;

		T X, Y, Z;

		Vec3() = default;

		Vec3(T p_x, T p_y, T p_z) : X(p_x), Y(p_y), Z(p_z) {}

		explicit Vec3(T p_scalar) : X(p_scalar), Y(p_scalar), Z(p_scalar) {}

		Vec3(const glm::vec3& p_value) : X(T(p_value.x)), Y(T(p_value.y)), Z(T(p_value.z)) {}
	};

	template<typename T>
	struct Vec4
	{
		using Scalar = T;

		T X, Y, Z, W;

		Vec4() = default;

		Vec4(T p_x, T p_y, T p_z, T p_w) : X(p_x), Y(p_y), Z(p_z), W(p_w) {}

		Vec4(Vec3<T> p_xyz, T p_w) : X(p_xyz.X), Y(p_xyz.Y), Z(p_xyz.Z), W(p_w) {}

		explicit Vec4(T p_scalar) : X(p_scalar), Y(p_scalar), Z(p_scalar), W(p_scalar) {}

		Vec4(const glm::vec4& p_value) : X(T(p_value.x)), Y(T(p_value.y)), Z(T(p_value.z)), W(T(p_value.w)) {}

		Vec3<T> RGB() const { return { X, Y, Z }; }

		T R() const { return X; }

		T G() const { return Y; }

		T B() const { return Z; }

		T A() const { return W; }
	};

	template<typename T> Vec2<T> operator+(Vec2<T> p_a, Vec2<T> p_b) { return { p_a.X + p_b.X, p_a.Y + p_b.Y }; }

	template<typename T> Vec2<T> operator-(Vec2<T> p_a, Vec2<T> p_b) { return { p_a.X - p_b.X, p_a.Y - p_b.Y }; }

	template<typename T> Vec2<T> operator*(Vec2<T> p_a, T p_s) { return { p_a.X * p_s, p_a.Y * p_s }; }

	template<typename T> Vec3<T> operator+(Vec3<T> p_a, Vec3<T> p_b) { return { p_a.X + p_b.X, p_a.Y + p_b.Y, p_a.Z + p_b.Z }; }

	template<typename T> Vec3<T> operator-(Vec3<T> p_a, Vec3<T> p_b) { return { p_a.X - p_b.X, p_a.Y - p_b.Y, p_a.Z - p_b.Z }; }

	template<typename T> Vec3<T> operator*(Vec3<T> p_a, Vec3<T> p_b) { return { p_a.X * p_b.X, p_a.Y * p_b.Y, p_a.Z * p_b.Z }; }

	template<typename T> Vec3<T> operator*(Vec3<T> p_a, T p_s) { return { p_a.X * p_s, p_a.Y * p_s, p_a.Z * p_s }; }

	template<typename T> Vec3<T> operator/(Vec3<T> p_a, T p_s) { return { p_a.X / p_s, p_a.Y / p_s, p_a.Z / p_s }; }

	template<typename T> Vec3<T>& operator+=(Vec3<T>& p_a, Vec3<T> p_b) { p_a.X += p_b.X; p_a.Y += p_b.Y; p_a.Z += p_b.Z; return p_a; }

	template<typename T> Vec4<T> operator*(Vec4<T> p_a, Vec4<T> p_b) { return { p_a.X * p_b.X, p_a.Y * p_b.Y, p_a.Z * p_b.Z, p_a.W * p_b.W }; }

	template<typename T> Vec4<T> operator*(Vec4<T> p_a, T p_s) { return { p_a.X * p_s, p_a.Y * p_s, p_a.Z * p_s, p_a.W * p_s }; }

	template<typename T> T Dot(Vec3<T> p_a, Vec3<T> p_b) { return p_a.X * p_b.X + p_a.Y * p_b.Y + p_a.Z * p_b.Z; }

	template<typename T> T Length(Vec3<T> p_v) { return Sqrt(Dot(p_v, p_v)); }

	template<typename T> Vec3<T> Normalize(Vec3<T> p_v) { return p_v * (T(1.0f) / Length(p_v)); }

	template<typename T> Vec3<T> Cross(Vec3<T> p_a, Vec3<T> p_b)
	{
		return { p_a.Y * p_b.Z - p_a.Z * p_b.Y, p_a.Z * p_b.X - p_a.X * p_b.Z, p_a.X * p_b.Y - p_a.Y * p_b.X };
	}

	template<typename T> Vec3<T> Reflect(Vec3<T> p_incident, Vec3<T> p_normal)
	{
		return p_incident - p_normal * (T(2.0f) * Dot(p_incident, p_normal));
	}

	template<typename T> Vec3<T> Pow(Vec3<T> p_v, T p_exp) { return { Pow(p_v.X, p_exp), Pow(p_v.Y, p_exp), Pow(p_v.Z, p_exp) }; }

	template<typename T> Vec3<T> Min(Vec3<T> p_a, Vec3<T> p_b) { return { Min(p_a.X, p_b.X), Min(p_a.Y, p_b.Y), Min(p_a.Z, p_b.Z) }; }

	template<typename T> Vec3<T> Max(Vec3<T> p_a, Vec3<T> p_b) { return { Max(p_a.X, p_b.X), Max(p_a.Y, p_b.Y), Max(p_a.Z, p_b.Z) }; }

	template<typename T> Vec3<T> Saturate(Vec3<T> p_v) { return { Saturate(p_v.X), Saturate(p_v.Y), Saturate(p_v.Z) }; }

	template<typename T> Vec3<T> Mix(Vec3<T> p_a, Vec3<T> p_b, T p_t) { return p_a + (p_b - p_a) * p_t; }
}
