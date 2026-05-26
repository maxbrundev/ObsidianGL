#pragma once

#include <cstdint>

namespace ObsidianGL::Geometry
{
	enum class EClipPlane : uint8_t
	{
		NEAR,
		FAR,
		LEFT,
		RIGHT,
		BOTTOM,
		TOP
	};
}
