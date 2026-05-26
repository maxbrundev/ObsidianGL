#pragma once

#include "OnyxEngine/RHI/Common/TVertexArray.h"
#include "OnyxEngine/RHI/Software/SWVertexBuffer.h"
#include "OnyxEngine/RHI/Software/SWIndexBuffer.h"

namespace OnyxEngine::RHI
{
	struct SWVertexArrayContext
	{
		
	};

	using SWVertexArray = TVertexArray<EBackendType::ObsidianGL, SWVertexArrayContext, SWVertexBufferContext, SWIndexBufferContext, SWBufferContext>;
}
