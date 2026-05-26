#pragma once

#include <cstdint>

#include "ObsidianGL/Defines/Defines.h"
#include "ObsidianGL/Graphics/Texture.h"
#include "ObsidianGL/Programs/Program.h"
#include "ObsidianGL/Programs/VaryingStorage.h"
#include "ObsidianGL/UniformBlock.h"

namespace ObsidianGL::Rasterization::Tiling
{
	struct ProgramContext
	{
		const ObsidianGL::UniformBlock* Uniforms = nullptr;
		ObsidianGL::Programs::VaryingStorage Varyings;
		const ObsidianGL::Graphics::Texture* ResolvedTextures[OGL_MAX_TEXTURE_UNITS] = {};
		uint8_t ResolvedTextureCount = 0;
	};
}
