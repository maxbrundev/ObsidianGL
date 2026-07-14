#pragma once

#include "OnyxRendering/RHI/Common/TUniformBuffer.h"
#include "OnyxRendering/RHI/OpenGL/GLBuffer.h"

namespace OnyxRendering::RHI
{
	struct GLUniformBufferContext
	{
		
	};

	using GLUniformBuffer = TUniformBuffer<EBackendType::OpenGL, GLUniformBufferContext, GLBufferContext>;
}
