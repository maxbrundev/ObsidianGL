#pragma once

#include "OnyxEngine/RHI/Common/TVertexBuffer.h"
#include "OnyxEngine/RHI/OpenGL/GLBuffer.h"

namespace OnyxEngine::RHI
{
	struct GLVertexBufferContext
	{
		
	};

	using GLVertexBuffer = TVertexBuffer<EBackendType::OpenGL, GLVertexBufferContext, GLBufferContext>;
}
