#pragma once

#include "OnyxRendering/RHI/Common/TShaderStorageBuffer.h"
#include "OnyxRendering/RHI/OpenGL/GLBuffer.h"

namespace OnyxRendering::RHI
{
	struct GLShaderStorageBufferContext
	{
		
	};

	using GLShaderStorageBuffer = TShaderStorageBuffer<EBackendType::OpenGL, GLShaderStorageBufferContext, GLBufferContext>;
}
