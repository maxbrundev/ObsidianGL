#pragma once

#include <cstdint>

namespace OnyxEngine::Rendering::Settings
{
	enum class ERasterizationMode : uint8_t
	{
		FILL,
		LINE,
		POINT
	};
}
