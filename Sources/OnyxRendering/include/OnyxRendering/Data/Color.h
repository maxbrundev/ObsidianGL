#pragma once

#include <cstdint>
#include <tuple>

#include <glm/vec3.hpp>
#include <glm/vec4.hpp>

namespace OnyxRendering::Data
{
	struct Color
	{
		static const Color Red;
		static const Color Green;
		static const Color Blue;
		static const Color White;
		static const Color Black;

		uint8_t R;
		uint8_t G;
		uint8_t B;
		uint8_t A;

		Color(uint8_t p_r = 255, uint8_t p_g = 255, uint8_t p_b = 255, uint8_t p_a = 255);
		Color(uint32_t p_packedRGBA);
		Color(const glm::vec3& p_normalized);
		Color(const glm::vec4& p_normalized);

		uint32_t Pack() const;

		std::tuple<float, float, float, float> GetNormalized() const;
		glm::vec3 GetNormalizedVec3() const;
		glm::vec4 GetNormalizedVec4() const;

		Color& operator+=(const Color& p_color);

		static Color Mix(const Color& p_a, const Color& p_b, float p_alpha);
	};
}
