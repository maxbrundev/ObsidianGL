#pragma once

#include "OnyxRendering/RHI/Common/TIndexBuffer.h"
#include "OnyxRendering/RHI/Software/SWBuffer.h"

namespace OnyxRendering::RHI
{
	struct SWIndexBufferContext
	{
		
	};

	using SWIndexBuffer = TIndexBuffer<EBackendType::ObsidianGL, SWIndexBufferContext, SWBufferContext>;
}
