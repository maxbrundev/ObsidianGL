#pragma once

#include <cstdint>

#include "ObsidianGL/Rasterization/Tiling/BinnedPrimitive.h"
#include "ObsidianGL/Rasterization/Tiling/ProgramContext.h"

namespace ObsidianGL::Rasterization::Tiling
{
	using RasterizeCallback = void(*)(const BinnedPrimitive& p_primitive, const ProgramContext* p_programContext, int32_t p_tileMinX, int32_t p_tileMinY, int32_t p_tileMaxX, int32_t p_tileMaxY);
}
