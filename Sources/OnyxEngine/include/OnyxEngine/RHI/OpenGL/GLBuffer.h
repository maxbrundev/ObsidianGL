#pragma once

#include <cstdint>

#include "OnyxEngine/RHI/Common/TBuffer.h"

namespace OnyxEngine::RHI
{
	struct GLBufferContext
	{
		uint32_t ID = 0;
		Rendering::Settings::EBufferType Type = Rendering::Settings::EBufferType::UNKNOWN;
		uint64_t AllocatedBytes = 0;
	};

	using GLBuffer = TBuffer<EBackendType::OpenGL, GLBufferContext>;
}
