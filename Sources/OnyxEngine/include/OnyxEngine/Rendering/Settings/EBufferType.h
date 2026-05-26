#pragma once

#include <cstdint>

namespace OnyxEngine::Rendering::Settings
{
	enum class EBufferType : uint8_t
	{
		UNKNOWN,
		VERTEX,
		INDEX,
		UNIFORM,
		SHADER_STORAGE
	};
}
