#pragma once

#include <cstdint>

#include "OnyxEngine/RHI/Common/TBuffer.h"

namespace OnyxEngine::RHI
{
	struct SWBufferContext
	{
		uint32_t PoolId = 0;
		Rendering::Settings::EBufferType Type = Rendering::Settings::EBufferType::UNKNOWN;
		uint64_t AllocatedBytes = 0;
	};

	using SWBuffer = TBuffer<EBackendType::ObsidianGL, SWBufferContext>;
}
