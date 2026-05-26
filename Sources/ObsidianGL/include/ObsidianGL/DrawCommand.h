#pragma once

#include <cstdint>

#include "ObsidianGL/Defines/Defines.h"
#include "ObsidianGL/FixedFunctionState.h"
#include "ObsidianGL/UniformBlock.h"

namespace ObsidianGL::Programs
{
	class Program;
}

namespace ObsidianGL
{
	struct DrawCommand
	{
		uint32_t VertexBuffer = 0;

		uint32_t VertexOffset = 0;
		uint32_t VertexCount = 0;

		uint32_t IndexBuffer = 0;
		uint32_t IndexCount = 0;

		uint16_t Mode = OGL_TRIANGLES;

		Programs::Program* ActiveProgram = nullptr;

		uint32_t Textures[OGL_MAX_TEXTURE_UNITS] = {};
		UniformBlock Uniforms;

		uint32_t Target = 0;

		bool DepthTest = true;
		bool DepthWrite = true;
		uint16_t DepthFunc = OGL_LESS;

		bool CullEnabled = true;
		uint16_t CullFace = OGL_BACK;
		uint16_t FrontFace = OGL_CCW;
		uint16_t PolygonModeFront = OGL_FILL;
		uint16_t PolygonModeBack = OGL_FILL;

		bool Blend = false;
		uint16_t BlendSource = OGL_ONE;
		uint16_t BlendDestination = OGL_ZERO;

		bool AlphaTestEnabled = false;
		uint16_t AlphaFunc = OGL_ALWAYS;
		float AlphaRef = 0.0f;

		bool ColorMaskR = true;
		bool ColorMaskG = true;
		bool ColorMaskB = true;
		bool ColorMaskA = true;

		float PointSize = 1.0f;
		float LineWidth = 1.0f;

		int32_t ViewportX = 0;
		int32_t ViewportY = 0;
		uint32_t ViewportWidth = 0;
		uint32_t ViewportHeight = 0;

		FixedFunctionState FixedFunctionState;
	};
}
