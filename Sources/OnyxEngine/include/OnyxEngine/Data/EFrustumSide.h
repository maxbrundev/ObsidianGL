#pragma once

#include <cstdint>

namespace OnyxEngine::Data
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
