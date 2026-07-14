#pragma once

#include "OnyxRendering/RHI/Backend.h"

#if defined(ONYX_BACKEND_OPENGL)
	#include "OnyxRendering/RHI/OpenGL/GLVertexBuffer.h"
#else
	#include "OnyxRendering/RHI/Software/SWVertexBuffer.h"
#endif

namespace OnyxRendering::RHI
{
#if defined(ONYX_BACKEND_OPENGL)
	using VertexBuffer = GLVertexBuffer;
#else
	using VertexBuffer = SWVertexBuffer;
#endif
}
