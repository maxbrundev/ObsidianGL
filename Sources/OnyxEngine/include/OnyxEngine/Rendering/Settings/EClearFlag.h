#pragma once

#include <cstdint>

namespace OnyxEngine::Rendering::Settings
{
	enum class EClearFlag : uint8_t
	{
		COLOR,
		DEPTH,
		STENCIL
	};
}
