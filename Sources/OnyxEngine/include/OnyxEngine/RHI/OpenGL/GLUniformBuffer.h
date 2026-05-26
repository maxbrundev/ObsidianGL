#pragma once

#include "OnyxEngine/RHI/Common/TUniformBuffer.h"
#include "OnyxEngine/RHI/OpenGL/GLBuffer.h"

namespace OnyxEngine::RHI
{
	struct GLUniformBufferContext
	{
		
	};

	using GLUniformBuffer = TUniformBuffer<EBackendType::OpenGL, GLUniformBufferContext, GLBufferContext>;
}
