#pragma once

#include <cstdint>

namespace OnyxRendering::Settings
{
	enum class EPrimitiveMode : uint8_t
	{
		TRIANGLES,
		LINES,
		POINTS,
		TRIANGLE_STRIP,
		QUADS
	};
}
