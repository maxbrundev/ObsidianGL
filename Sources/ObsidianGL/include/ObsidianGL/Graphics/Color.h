#pragma once

#include <cstdint>

#include <glm/vec4.hpp>

namespace ObsidianGL::Graphics
{
	std::uint32_t PackColor(const glm::vec4& p_color);

	inline void UnpackColorToFloat(uint32_t p_packed, float& p_r, float& p_g, float& p_b, float& p_a)
	{
		constexpr float inv255 = 1.0f / 255.0f;

		p_r = static_cast<float>((p_packed >> 24) & 0xFF) * inv255;
		p_g = static_cast<float>((p_packed >> 16) & 0xFF) * inv255;
		p_b = static_cast<float>((p_packed >> 8) & 0xFF) * inv255;
		p_a = static_cast<float>(p_packed & 0xFF) * inv255;
	}
}