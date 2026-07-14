#pragma once

#include <cstdint>

#include "OnyxRendering/RHI/Common/TBuffer.h"

namespace OnyxRendering::RHI
{
	struct GLBufferContext
	{
		uint32_t ID = 0;
		OnyxRendering::Settings::EBufferType Type = OnyxRendering::Settings::EBufferType::UNKNOWN;
		uint64_t AllocatedBytes = 0;
	};

	using GLBuffer = TBuffer<EBackendType::OpenGL, GLBufferContext>;
}
