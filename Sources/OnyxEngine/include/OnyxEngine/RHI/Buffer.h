#pragma once

#include "OnyxEngine/RHI/Backend.h"

#if defined(ONYX_BACKEND_OPENGL)
	#include "OnyxEngine/RHI/OpenGL/GLBuffer.h"
#else
	#include "OnyxEngine/RHI/Software/SWBuffer.h"
#endif

namespace OnyxEngine::RHI
{
#if defined(ONYX_BACKEND_OPENGL)
	using Buffer = GLBuffer;
#else
	using Buffer = SWBuffer;
#endif
}
