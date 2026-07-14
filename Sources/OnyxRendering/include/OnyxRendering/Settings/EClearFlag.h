#pragma once

#include <cstdint>

namespace OnyxRendering::Settings
{
	enum class EClearFlag : uint8_t
	{
		COLOR,
		DEPTH,
		STENCIL
	};
}
