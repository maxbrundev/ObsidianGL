#pragma once

#include "OnyxRendering/RHI/Common/TShaderStorageBuffer.h"
#include "OnyxRendering/RHI/Software/SWBuffer.h"

namespace OnyxRendering::RHI
{
	struct SWShaderStorageBufferContext
	{
		
	};

	using SWShaderStorageBuffer = TShaderStorageBuffer<EBackendType::ObsidianGL, SWShaderStorageBufferContext, SWBufferContext>;
}
