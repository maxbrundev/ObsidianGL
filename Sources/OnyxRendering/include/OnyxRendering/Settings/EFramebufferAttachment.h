#pragma once

#include <cstdint>

namespace OnyxRendering::Settings
{
	enum class EFramebufferAttachment : uint8_t
	{
		COLOR,
		DEPTH,
		STENCIL,
		DEPTH_STENCIL
	};
}
