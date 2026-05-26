#pragma once

#include <cstdint>

namespace OnyxEngine::Rendering::Settings
{
	enum class EWrapMode : uint8_t
	{
		REPEAT,
		CLAMP_TO_EDGE,
		CLAMP_TO_BORDER,
		MIRRORED_REPEAT,
		MIRROR_CLAMP_TO_EDGE
	};
}
