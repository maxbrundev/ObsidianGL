#include "OnyxRendering/Data/Color.h"

#include <algorithm>
#include <cmath>

namespace OnyxRendering::Data
{
	const Color Color::Red = Color(255, 0, 0, 255);
	const Color Color::Green = Color( 0, 255, 0, 255);
	const Color Color::Blue = Color( 0, 0, 255, 255);
	const Color Color::White = Color(255, 255, 255, 255);
	const Color Color::Black = Color( 0, 0, 0, 255);

	Color::Color(uint8_t p_r, uint8_t p_g, uint8_t p_b, uint8_t p_a) :
		R(p_r), G(p_g), B(p_b), A(p_a)
	{
	}

	Color::Color(uint32_t p_packedRGBA) :
		R(static_cast<uint8_t>((p_packedRGBA >> 24) & 0xFF)),
		G(static_cast<uint8_t>((p_packedRGBA >> 16) & 0xFF)),
		B(static_cast<uint8_t>((p_packedRGBA >> 8) & 0xFF)),
		A(static_cast<uint8_t>( p_packedRGBA & 0xFF))
	{
	}

	Color::Color(const glm::vec3& p_normalized) :
		R(static_cast<uint8_t>(std::clamp(p_normalized.r, 0.0f, 1.0f) * 255.0f)),
		G(static_cast<uint8_t>(std::clamp(p_normalized.g, 0.0f, 1.0f) * 255.0f)),
		B(static_cast<uint8_t>(std::clamp(p_normalized.b, 0.0f, 1.0f) * 255.0f)),
		A(255)
	{
	}

	Color::Color(const glm::vec4& p_normalized) :
		R(static_cast<uint8_t>(std::clamp(p_normalized.r, 0.0f, 1.0f) * 255.0f)),
		G(static_cast<uint8_t>(std::clamp(p_normalized.g, 0.0f, 1.0f) * 255.0f)),
		B(static_cast<uint8_t>(std::clamp(p_normalized.b, 0.0f, 1.0f) * 255.0f)),
		A(static_cast<uint8_t>(std::clamp(p_normalized.a, 0.0f, 1.0f) * 255.0f))
	{
	}

	uint32_t Color::Pack() const
	{
		return (static_cast<uint32_t>(R) << 24)
		     | (static_cast<uint32_t>(G) << 16)
		     | (static_cast<uint32_t>(B) << 8)
		     | static_cast<uint32_t>(A);
	}

	std::tuple<float, float, float, float> Color::GetNormalized() const
	{
		return {
			R / 255.0f,
			G / 255.0f,
			B / 255.0f,
			A / 255.0f
		};
	}

	glm::vec3 Color::GetNormalizedVec3() const
	{
		return { R / 255.0f, G / 255.0f, B / 255.0f };
	}

	glm::vec4 Color::GetNormalizedVec4() const
	{
		return { R / 255.0f, G / 255.0f, B / 255.0f, A / 255.0f };
	}

	Color& Color::operator+=(const Color& p_color)
	{
		R = static_cast<uint8_t>(std::min(255, static_cast<int>(R) + p_color.R));
		G = static_cast<uint8_t>(std::min(255, static_cast<int>(G) + p_color.G));
		B = static_cast<uint8_t>(std::min(255, static_cast<int>(B) + p_color.B));
		A = static_cast<uint8_t>(std::min(255, static_cast<int>(A) + p_color.A));

		return *this;
	}

	Color Color::Mix(const Color& p_a, const Color& p_b, float p_alpha)
	{
		p_alpha = std::clamp(p_alpha, 0.0f, 1.0f);

		return Color(
			static_cast<uint8_t>(p_a.R + (p_b.R - p_a.R) * p_alpha),
			static_cast<uint8_t>(p_a.G + (p_b.G - p_a.G) * p_alpha),
			static_cast<uint8_t>(p_a.B + (p_b.B - p_a.B) * p_alpha),
			static_cast<uint8_t>(p_a.A + (p_b.A - p_a.A) * p_alpha)
		);
	}
}
