#pragma once

#include "OnyxRendering/RHI/Common/TVertexBuffer.h"
#include "OnyxRendering/RHI/OpenGL/GLBuffer.h"

namespace OnyxRendering::RHI
{
	struct GLVertexBufferContext
	{
		
	};

	using GLVertexBuffer = TVertexBuffer<EBackendType::OpenGL, GLVertexBufferContext, GLBufferContext>;
}
