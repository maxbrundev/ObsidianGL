#pragma once

#include <cstdint>

#include <immintrin.h>

#include "ObsidianGL/Shading/Math.h"
#include "ObsidianGL/Graphics/Texture.h"
#include "ObsidianGL/Graphics/Color.h"

namespace ObsidianGL::Shading
{
	struct Sampler2D
	{
		const Graphics::Texture* Texture = nullptr;

		Vec4<float> Sample(Vec2<float> p_uv) const
		{
			if (!Texture)
			{
				return Vec4<float>(0.0f, 0.0f, 0.0f, 1.0f);
			}

			uint32_t texel = Texture->Sample(p_uv.X, p_uv.Y);

			float r;
			float g;
			float b;
			float a;
			Graphics::UnpackColorToFloat(texel, r, g, b, a);

			return { r, g, b, a };
		}

		Vec4<Float8> Sample(Vec2<Float8> p_uv) const
		{
			if (!Texture)
			{
				return Vec4<Float8>(Float8(0.0f), Float8(0.0f), Float8(0.0f), Float8(1.0f));
			}

			alignas(32) float u[8];
			alignas(32) float v[8];
			_mm256_store_ps(u, p_uv.X.Value);
			_mm256_store_ps(v, p_uv.Y.Value);

			alignas(32) uint32_t texels[8];
			Texture->SampleNearest8_AVX2(u, v, texels);

			const __m256i packed = _mm256_load_si256(reinterpret_cast<const __m256i*>(texels));
			const __m256 inverse255 = _mm256_set1_ps(1.0f / 255.0f);
			const __m256i mask = _mm256_set1_epi32(0xFF);

			Float8 r = _mm256_mul_ps(_mm256_cvtepi32_ps(_mm256_and_si256(_mm256_srli_epi32(packed, 24), mask)), inverse255);
			Float8 g = _mm256_mul_ps(_mm256_cvtepi32_ps(_mm256_and_si256(_mm256_srli_epi32(packed, 16), mask)), inverse255);
			Float8 b = _mm256_mul_ps(_mm256_cvtepi32_ps(_mm256_and_si256(_mm256_srli_epi32(packed, 8), mask)), inverse255);
			Float8 a = _mm256_mul_ps(_mm256_cvtepi32_ps(_mm256_and_si256(packed, mask)), inverse255);

			return { r, g, b, a };
		}

		Vec4<Float4> Sample(Vec2<Float4> p_uv) const
		{
			if (!Texture)
			{
				return Vec4<Float4>(Float4(0.0f), Float4(0.0f), Float4(0.0f), Float4(1.0f));
			}

			alignas(16) float u[4];
			alignas(16) float v[4];
			_mm_store_ps(u, p_uv.X.Value);
			_mm_store_ps(v, p_uv.Y.Value);

			alignas(16) uint32_t texels[4];
			Texture->SampleNearest4_SSE(u, v, texels);

			const __m128i packed = _mm_load_si128(reinterpret_cast<const __m128i*>(texels));
			const __m128 inverse255 = _mm_set1_ps(1.0f / 255.0f);
			const __m128i mask = _mm_set1_epi32(0xFF);

			Float4 r = _mm_mul_ps(_mm_cvtepi32_ps(_mm_and_si128(_mm_srli_epi32(packed, 24), mask)), inverse255);
			Float4 g = _mm_mul_ps(_mm_cvtepi32_ps(_mm_and_si128(_mm_srli_epi32(packed, 16), mask)), inverse255);
			Float4 b = _mm_mul_ps(_mm_cvtepi32_ps(_mm_and_si128(_mm_srli_epi32(packed, 8), mask)), inverse255);
			Float4 a = _mm_mul_ps(_mm_cvtepi32_ps(_mm_and_si128(packed, mask)), inverse255);

			return { r, g, b, a };
		}
	};

	struct SamplerCube
	{
		const Graphics::Texture* Texture = nullptr;

		uint32_t SampleDirection(float p_x, float p_y, float p_z) const
		{
			const float absX = std::fabs(p_x);
			const float absY = std::fabs(p_y);
			const float absZ = std::fabs(p_z);

			uint32_t face;
			float u;
			float v;
			float majorAxis;

			if (absX >= absY && absX >= absZ)
			{
				majorAxis = absX;

				if (p_x > 0.0f)
				{
					face = 0;
					u = -p_z;
					v = -p_y;
				}
				else
				{
					face = 1;
					u = p_z;
					v = -p_y;
				}
			}
			else if (absY >= absX && absY >= absZ)
			{
				majorAxis = absY;

				if (p_y > 0.0f)
				{
					face = 2;
					u = p_x;
					v = p_z;
				}
				else
				{
					face = 3;
					u = p_x;
					v = -p_z;
				}
			}
			else
			{
				majorAxis = absZ;

				if (p_z > 0.0f)
				{
					face = 4;
					u = p_x;
					v = -p_y;
				}
				else
				{
					face = 5;
					u = -p_x;
					v = -p_y;
				}
			}

			const float inverseMajor = (majorAxis > 0.0f) ? (0.5f / majorAxis) : 0.0f;

			return Texture->SampleFace(face, u * inverseMajor + 0.5f, v * inverseMajor + 0.5f);
		}

		Vec4<float> Sample(Vec2<float>) const
		{
			return Vec4<float>(0.0f, 0.0f, 0.0f, 1.0f);
		}

		Vec4<float> Sample(Vec3<float> p_direction) const
		{
			if (!Texture)
			{
				return Vec4<float>(0.0f, 0.0f, 0.0f, 1.0f);
			}

			uint32_t texel = SampleDirection(p_direction.X, p_direction.Y, p_direction.Z);

			float r;
			float g;
			float b;
			float a;
			Graphics::UnpackColorToFloat(texel, r, g, b, a);

			return { r, g, b, a };
		}

		Vec4<Float8> Sample(Vec3<Float8> p_direction) const
		{
			if (!Texture)
			{
				return Vec4<Float8>(Float8(0.0f), Float8(0.0f), Float8(0.0f), Float8(1.0f));
			}

			alignas(32) float x[8];
			alignas(32) float y[8];
			alignas(32) float z[8];
			_mm256_store_ps(x, p_direction.X.Value);
			_mm256_store_ps(y, p_direction.Y.Value);
			_mm256_store_ps(z, p_direction.Z.Value);

			alignas(32) uint32_t texels[8];

			for (int i = 0; i < 8; ++i)
			{
				texels[i] = SampleDirection(x[i], y[i], z[i]);
			}

			const __m256i packed = _mm256_load_si256(reinterpret_cast<const __m256i*>(texels));
			const __m256 inverse255 = _mm256_set1_ps(1.0f / 255.0f);
			const __m256i mask = _mm256_set1_epi32(0xFF);

			Float8 r = _mm256_mul_ps(_mm256_cvtepi32_ps(_mm256_and_si256(_mm256_srli_epi32(packed, 24), mask)), inverse255);
			Float8 g = _mm256_mul_ps(_mm256_cvtepi32_ps(_mm256_and_si256(_mm256_srli_epi32(packed, 16), mask)), inverse255);
			Float8 b = _mm256_mul_ps(_mm256_cvtepi32_ps(_mm256_and_si256(_mm256_srli_epi32(packed, 8), mask)), inverse255);
			Float8 a = _mm256_mul_ps(_mm256_cvtepi32_ps(_mm256_and_si256(packed, mask)), inverse255);

			return { r, g, b, a };
		}

		Vec4<Float4> Sample(Vec3<Float4> p_direction) const
		{
			if (!Texture)
			{
				return Vec4<Float4>(Float4(0.0f), Float4(0.0f), Float4(0.0f), Float4(1.0f));
			}

			alignas(16) float x[4];
			alignas(16) float y[4];
			alignas(16) float z[4];
			_mm_store_ps(x, p_direction.X.Value);
			_mm_store_ps(y, p_direction.Y.Value);
			_mm_store_ps(z, p_direction.Z.Value);

			alignas(16) uint32_t texels[4];

			for (int i = 0; i < 4; ++i)
			{
				texels[i] = SampleDirection(x[i], y[i], z[i]);
			}

			const __m128i packed = _mm_load_si128(reinterpret_cast<const __m128i*>(texels));
			const __m128 inverse255 = _mm_set1_ps(1.0f / 255.0f);
			const __m128i mask = _mm_set1_epi32(0xFF);

			Float4 r = _mm_mul_ps(_mm_cvtepi32_ps(_mm_and_si128(_mm_srli_epi32(packed, 24), mask)), inverse255);
			Float4 g = _mm_mul_ps(_mm_cvtepi32_ps(_mm_and_si128(_mm_srli_epi32(packed, 16), mask)), inverse255);
			Float4 b = _mm_mul_ps(_mm_cvtepi32_ps(_mm_and_si128(_mm_srli_epi32(packed, 8), mask)), inverse255);
			Float4 a = _mm_mul_ps(_mm_cvtepi32_ps(_mm_and_si128(packed, mask)), inverse255);

			return { r, g, b, a };
		}
	};
}
