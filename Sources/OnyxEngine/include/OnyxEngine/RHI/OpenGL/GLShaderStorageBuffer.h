#pragma once

#include "OnyxEngine/RHI/Common/TShaderStorageBuffer.h"
#include "OnyxEngine/RHI/OpenGL/GLBuffer.h"

namespace OnyxEngine::RHI
{
	struct GLShaderStorageBufferContext
	{
		
	};

	using GLShaderStorageBuffer = TShaderStorageBuffer<EBackendType::OpenGL, GLShaderStorageBufferContext, GLBufferContext>;
}
