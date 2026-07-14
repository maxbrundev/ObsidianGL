#pragma once

#include <cstdint>

namespace OnyxRendering::Settings
{
	enum class ERasterizationMode : uint8_t
	{
		FILL,
		LINE,
		POINT
	};
}
