#pragma once

#include "OnyxRendering/RHI/Common/TUniformBuffer.h"
#include "OnyxRendering/RHI/Software/SWBuffer.h"

namespace OnyxRendering::RHI
{
	struct SWUniformBufferContext
	{
		
	};

	using SWUniformBuffer = TUniformBuffer<EBackendType::ObsidianGL, SWUniformBufferContext, SWBufferContext>;
}
