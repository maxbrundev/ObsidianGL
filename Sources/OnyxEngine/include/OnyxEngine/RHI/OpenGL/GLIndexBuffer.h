#pragma once

#include "OnyxEngine/RHI/Common/TIndexBuffer.h"
#include "OnyxEngine/RHI/OpenGL/GLBuffer.h"

namespace OnyxEngine::RHI
{
	struct GLIndexBufferContext
	{

	};

	using GLIndexBuffer = TIndexBuffer<EBackendType::OpenGL, GLIndexBufferContext, GLBufferContext>;
}
