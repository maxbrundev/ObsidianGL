#pragma once

#include "OnyxRendering/RHI/Common/TIndexBuffer.h"
#include "OnyxRendering/RHI/OpenGL/GLBuffer.h"

namespace OnyxRendering::RHI
{
	struct GLIndexBufferContext
	{

	};

	using GLIndexBuffer = TIndexBuffer<EBackendType::OpenGL, GLIndexBufferContext, GLBufferContext>;
}
