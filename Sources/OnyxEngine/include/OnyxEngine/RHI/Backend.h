#pragma once

//#define ONYX_BACKEND_OPENGL

#if defined(ONYX_BACKEND_OPENGL)
	#include "OnyxEngine/RHI/OpenGL/GLBackend.h"
#else
	#include "OnyxEngine/RHI/Software/SWBackend.h"
#endif

namespace OnyxEngine::RHI
{
#if defined(ONYX_BACKEND_OPENGL)
	using Backend = GLBackend;
#else
	using Backend = SWBackend;
#endif
}
