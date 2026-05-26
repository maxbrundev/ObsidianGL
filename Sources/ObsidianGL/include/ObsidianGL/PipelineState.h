#pragma once

#include <cstdint>

#include "ObsidianGL/Defines/Defines.h"

namespace ObsidianGL
{
	struct PipelineState
	{
		bool DepthTest = true;
		bool DepthWrite = true;
		uint16_t DepthFunc = OGL_LESS;

		bool CullEnabled = true;
		uint16_t CullFace = OGL_BACK;
		uint16_t FrontFace = OGL_CCW;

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

		uint16_t PolygonModeFront = OGL_FILL;
		uint16_t PolygonModeBack = OGL_FILL;

		float PointSize = 1.0f;
		float LineWidth = 1.0f;
	};
}