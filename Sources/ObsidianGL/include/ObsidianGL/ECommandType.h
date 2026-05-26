#pragma once

#include <cstdint>

namespace ObsidianGL
{
	enum class ECommandType : uint8_t
	{
		SET_CLEAR_COLOR,
		CLEAR,
		DRAW_BUFFER,
		DRAW_INDEXED
	};
}
