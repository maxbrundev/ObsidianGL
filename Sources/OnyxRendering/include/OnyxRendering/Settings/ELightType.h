#pragma once

#include <cstdint>

namespace OnyxRendering::Settings
{
	enum class ELightType : uint8_t
	{
		DIRECTIONAL,
		POINT,
		SPOT
	};
}
