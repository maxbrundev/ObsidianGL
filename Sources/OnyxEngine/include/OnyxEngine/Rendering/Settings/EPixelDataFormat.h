#pragma once

#include <cstdint>

namespace OnyxEngine::Rendering::Settings
{
	enum class EPixelDataFormat : uint8_t
	{
		COLOR_INDEX,
		STENCIL_INDEX,
		DEPTH_COMPONENT,
		RED,
		GREEN,
		BLUE,
		ALPHA,
		RGB,
		BGR,
		RGBA,
		BGRA,
		LUMINANCE,
		LUMINANCE_ALPHA
	};
}
