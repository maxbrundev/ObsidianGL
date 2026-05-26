#pragma once

#include "OnyxEngine/RHI/Backend.h"

#if defined(ONYX_BACKEND_OPENGL)
	#include "OnyxEngine/RHI/OpenGL/GLIndexBuffer.h"
#else
	#include "OnyxEngine/RHI/Software/SWIndexBuffer.h"
#endif

namespace OnyxEngine::RHI
{
#if defined(ONYX_BACKEND_OPENGL)
	using IndexBuffer = GLIndexBuffer;
#else
	using IndexBuffer = SWIndexBuffer;
#endif
}
