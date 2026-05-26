#pragma once

#include <cstdint>

namespace OnyxEngine::Inputs
{
	enum class EKeyState : uint8_t
	{
		KEY_UP,
		KEY_PRESSED,
		KEY_DOWN,
		KEY_RELEASED
	};
}
