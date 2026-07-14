#pragma once

#include <cstdint>

#include <glm/vec4.hpp>

#include "ObsidianGL/Rasterization/RasterizationState.h"
#include "ObsidianGL/Rasterization/TriangleSetup.h"
#include "ObsidianGL/Rasterization/Tiling/EPrimitiveType.h"

namespace ObsidianGL::Rasterization::Tiling
{
	struct BinnedPrimitive
	{
		EPrimitiveType Type;

		glm::vec4 ClipPos[2];

		uint32_t VaryingOffset;

		int32_t MinX;
		int32_t MinY;
		int32_t MaxX;
		int32_t MaxY;

		Rasterization::TriangleSetup TriangleSetup;
		// TODO: storing the full per-draw state on every single primitive is dumb, this is what makes the pool so fat, should reference the draw instead
		Rasterization::RasterizationState RasterizationState;
	};
}
