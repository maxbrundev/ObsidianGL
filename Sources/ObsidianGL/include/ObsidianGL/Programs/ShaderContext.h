#pragma once

#include <cstdint>

#include <glm/vec2.hpp>
#include <glm/vec4.hpp>

#include "ObsidianGL/API/Export.h"
#include "ObsidianGL/Programs/VaryingStorage.h"

namespace ObsidianGL::Graphics
{
	class Texture;
}

namespace ObsidianGL::Programs
{
	struct OBSIDIANGL_API ShaderContext
	{
		VaryingStorage* Varyings = nullptr;
		uint8_t CurrentVertex = 0;

		const Graphics::Texture* const* Textures = nullptr;
		uint8_t TextureCount = 0;

		void SetVarying(uint8_t p_slot, const glm::vec4& p_value)
		{
			Varyings->VertexData[CurrentVertex][p_slot] = p_value;
		}

		glm::vec4 GetVarying(uint8_t p_slot) const
		{
			return Varyings->Interpolated[p_slot];
		}

		glm::vec4 SampleTexture(uint8_t p_unit, const glm::vec2& p_uv) const;
	};
}
