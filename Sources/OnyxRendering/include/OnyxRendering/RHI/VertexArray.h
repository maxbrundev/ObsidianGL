#pragma once

#include "OnyxRendering/RHI/Backend.h"

#if defined(ONYX_BACKEND_OPENGL)
	#include "OnyxRendering/RHI/OpenGL/GLVertexArray.h"
#else
	#include "OnyxRendering/RHI/Software/SWVertexArray.h"
#endif

namespace OnyxRendering::RHI
{
#if defined(ONYX_BACKEND_OPENGL)
	using VertexArray = GLVertexArray;
#else
	using VertexArray = SWVertexArray;
#endif
}
