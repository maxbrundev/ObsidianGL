#pragma once

#include <cstdint>

#include <glm/vec2.hpp>
#include <glm/vec4.hpp>

#include "ObsidianGL/Graphics/Texture.h"
#include "ObsidianGL/Programs/Program.h"
#include "ObsidianGL/Rasterization/Tiling/EPrimitiveType.h"

namespace ObsidianGL::Rasterization::Tiling
{
	struct BinnedPrimitive
	{
		EPrimitiveType Type;

		glm::vec4 ClipPos[3];
		glm::vec4 Color[3];
		glm::vec2 TexCoord[3];

		int32_t MinX;
		int32_t MinY;
		int32_t MaxX;
		int32_t MaxY;

		const Graphics::Texture* Texture;
		bool DepthTest;
		bool DepthWrite;
		bool BlendEnabled;
		uint16_t BlendSource;
		uint16_t BlendDestination;
		bool ColorMaskR;
		bool ColorMaskG;
		bool ColorMaskB;
		bool ColorMaskA;

		bool CullEnabled;
		uint16_t CullFace;
		uint16_t FrontFace;
		uint16_t DepthFunc;
		bool AlphaTestEnabled;
		uint16_t AlphaFunc;
		float AlphaRef;

		Programs::Program* ActiveProgram = nullptr;
	};
}
