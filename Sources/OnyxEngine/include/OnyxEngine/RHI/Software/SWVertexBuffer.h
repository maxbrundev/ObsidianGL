#pragma once

#include "OnyxEngine/RHI/Common/TVertexBuffer.h"
#include "OnyxEngine/RHI/Software/SWBuffer.h"

namespace OnyxEngine::RHI
{
	struct SWVertexBufferContext
	{
		
	};

	using SWVertexBuffer = TVertexBuffer<EBackendType::ObsidianGL, SWVertexBufferContext, SWBufferContext>;
}
