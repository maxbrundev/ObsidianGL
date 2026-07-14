#pragma once

#include "OnyxRendering/RHI/Common/TVertexBuffer.h"
#include "OnyxRendering/RHI/Software/SWBuffer.h"

namespace OnyxRendering::RHI
{
	struct SWVertexBufferContext
	{
		
	};

	using SWVertexBuffer = TVertexBuffer<EBackendType::ObsidianGL, SWVertexBufferContext, SWBufferContext>;
}
