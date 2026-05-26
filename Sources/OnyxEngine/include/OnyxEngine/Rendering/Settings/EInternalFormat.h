#pragma once

#include <cstdint>

namespace OnyxEngine::Rendering::Settings
{
	enum class EInternalFormat : uint8_t
	{
		RGBA8,
		DEPTH24,
		DEPTH24_STENCIL8
	};
}
