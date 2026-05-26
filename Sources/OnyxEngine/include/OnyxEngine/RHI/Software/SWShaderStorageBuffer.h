#pragma once

#include "OnyxEngine/RHI/Common/TShaderStorageBuffer.h"
#include "OnyxEngine/RHI/Software/SWBuffer.h"

namespace OnyxEngine::RHI
{
	struct SWShaderStorageBufferContext
	{
		
	};

	using SWShaderStorageBuffer = TShaderStorageBuffer<EBackendType::ObsidianGL, SWShaderStorageBufferContext, SWBufferContext>;
}
