#pragma once

#include <cstdint>

#include "OnyxRendering/RHI/Common/TBuffer.h"

namespace OnyxRendering::RHI
{
	struct SWBufferContext
	{
		uint32_t PoolId = 0;
		OnyxRendering::Settings::EBufferType Type = OnyxRendering::Settings::EBufferType::UNKNOWN;
		uint64_t AllocatedBytes = 0;
	};

	using SWBuffer = TBuffer<EBackendType::ObsidianGL, SWBufferContext>;
}
