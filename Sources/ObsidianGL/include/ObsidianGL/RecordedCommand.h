#pragma once

#include <cstdint>

#include "ObsidianGL/DrawCommand.h"
#include "ObsidianGL/ECommandType.h"

namespace ObsidianGL
{
	struct RecordedCommand
	{
		ECommandType Type;
		DrawCommand Command;
		float ClearR = 0.0f;
		float ClearG = 0.0f;
		float ClearB = 0.0f;
		float ClearA = 0.0f;
		uint8_t ClearFlags = 0;
	};
}
