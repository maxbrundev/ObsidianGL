#pragma once

#include <cstdint>

namespace OnyxEngine::Rendering::Settings
{
	enum class EAccessSpecifier : uint8_t
	{
		STATIC_DRAW,
		DYNAMIC_DRAW,
		STREAM_DRAW
	};
}
