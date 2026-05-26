#pragma once

#include "OnyxEngine/RHI/Common/TUniformBuffer.h"
#include "OnyxEngine/RHI/Software/SWBuffer.h"

namespace OnyxEngine::RHI
{
	struct SWUniformBufferContext
	{
		
	};

	using SWUniformBuffer = TUniformBuffer<EBackendType::ObsidianGL, SWUniformBufferContext, SWBufferContext>;
}
