#pragma once

#include <cstdint>

namespace OnyxRendering::Settings
{
	enum class ECullFace : uint8_t
	{
		BACK,
		FRONT,
		FRONT_AND_BACK
	};
}
