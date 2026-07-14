#pragma once

#include "OnyxRendering/RHI/Common/TVertexArray.h"
#include "OnyxRendering/RHI/Software/SWVertexBuffer.h"
#include "OnyxRendering/RHI/Software/SWIndexBuffer.h"

namespace OnyxRendering::RHI
{
	struct SWVertexArrayContext
	{
		
	};

	using SWVertexArray = TVertexArray<EBackendType::ObsidianGL, SWVertexArrayContext, SWVertexBufferContext, SWIndexBufferContext, SWBufferContext>;
}
