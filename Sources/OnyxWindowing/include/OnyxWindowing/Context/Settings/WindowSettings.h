#pragma once

#include <cstdint>

namespace OnyxWindowing::Context::Settings
{
	struct WindowSettings
	{
		const char* Title;

		uint16_t Width;
		uint16_t Height;

		bool FullScreen = false;
		bool Resizable = true;

		uint32_t ExtraFlags = 0;
	};
}
