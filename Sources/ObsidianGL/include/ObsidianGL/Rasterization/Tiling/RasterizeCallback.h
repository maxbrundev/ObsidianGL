#pragma once

#include <cstdint>

namespace ObsidianGL::Rasterization::Tiling
{
	using RasterizeCallback = void(*)(uint32_t p_primitiveIndex, int32_t p_tileMinX, int32_t p_tileMinY, int32_t p_tileMaxX, int32_t p_tileMaxY);
}
