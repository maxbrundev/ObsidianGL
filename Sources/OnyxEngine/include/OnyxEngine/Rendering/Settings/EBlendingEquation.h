#pragma once

#include <cstdint>

namespace OnyxEngine::Rendering::Settings
{
	enum class EBlendingEquation : uint8_t
	{
		FUNC_ADD,
		FUNC_SUBTRACT,
		FUNC_REVERSE_SUBTRACT,
		MIN,
		MAX
	};
}
