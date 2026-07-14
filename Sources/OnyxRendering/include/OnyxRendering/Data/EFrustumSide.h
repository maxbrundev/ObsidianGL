#pragma once

#include <cstdint>

namespace OnyxRendering::Data
{
	enum class EFrustumSide : uint8_t
	{
		RIGHT,
		LEFT,
		BOTTOM,
		TOP,
		BACK,
		FRONT
	};
}
