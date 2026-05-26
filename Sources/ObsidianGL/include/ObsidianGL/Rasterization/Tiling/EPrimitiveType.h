#pragma once

#include <cstdint>

namespace ObsidianGL::Rasterization::Tiling
{
	enum class EPrimitiveType : uint8_t
	{
		TRIANGLE,
		LINE,
		POINT
	};
}
