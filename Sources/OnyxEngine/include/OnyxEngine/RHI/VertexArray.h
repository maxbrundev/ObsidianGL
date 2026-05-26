#pragma once

#include "OnyxEngine/RHI/Backend.h"

#if defined(ONYX_BACKEND_OPENGL)
	#include "OnyxEngine/RHI/OpenGL/GLVertexArray.h"
#else
	#include "OnyxEngine/RHI/Software/SWVertexArray.h"
#endif

namespace OnyxEngine::RHI
{
#if defined(ONYX_BACKEND_OPENGL)
	using VertexArray = GLVertexArray;
#else
	using VertexArray = SWVertexArray;
#endif
}
