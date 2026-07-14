#pragma once

#include <cstdint>

namespace ObsidianGL::Shading
{
	struct Shader;
}

namespace ObsidianGL::Rasterization
{
	struct RasterizationState
	{
		const Shading::Shader* Shader = nullptr;
		const void* Uniforms = nullptr;
		const void* UBO = nullptr;
		const void* SSBO = nullptr;
		uint32_t SSBOCount = 0;

		bool DepthTest = false;
		bool DepthWrite = false;
		uint16_t DepthFunc = 0;

		bool BlendEnabled = false;
		uint16_t BlendSource = 0;
		uint16_t BlendDestination = 0;

		bool ColorMaskR = true;
		bool ColorMaskG = true;
		bool ColorMaskB = true;
		bool ColorMaskA = true;

		bool CullEnabled = false;
		uint16_t CullFace = 0;
		uint16_t FrontFace = 0;

		bool AlphaTestEnabled = false;
		uint16_t AlphaFunc = 0;
		float AlphaRef = 0.0f;
	};
}
