#pragma once

#include "OnyxEngine/RHI/Common/TIndexBuffer.h"
#include "OnyxEngine/RHI/Software/SWBuffer.h"

namespace OnyxEngine::RHI
{
	struct SWIndexBufferContext
	{
		
	};

	using SWIndexBuffer = TIndexBuffer<EBackendType::ObsidianGL, SWIndexBufferContext, SWBufferContext>;
}
