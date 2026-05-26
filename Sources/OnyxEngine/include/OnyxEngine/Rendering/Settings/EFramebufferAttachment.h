#pragma once

#include <cstdint>

namespace OnyxEngine::Rendering::Settings
{
	enum class EFramebufferAttachment : uint8_t
	{
		COLOR,
		DEPTH,
		STENCIL,
		DEPTH_STENCIL
	};
}
