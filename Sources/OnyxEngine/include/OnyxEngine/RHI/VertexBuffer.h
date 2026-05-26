#pragma once

#include "OnyxEngine/RHI/Backend.h"

#if defined(ONYX_BACKEND_OPENGL)
	#include "OnyxEngine/RHI/OpenGL/GLVertexBuffer.h"
#else
	#include "OnyxEngine/RHI/Software/SWVertexBuffer.h"
#endif

namespace OnyxEngine::RHI
{
#if defined(ONYX_BACKEND_OPENGL)
	using VertexBuffer = GLVertexBuffer;
#else
	using VertexBuffer = SWVertexBuffer;
#endif
}
