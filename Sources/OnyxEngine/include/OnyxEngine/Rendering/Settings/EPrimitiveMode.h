#pragma once

#include <cstdint>

namespace OnyxEngine::Rendering::Settings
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
