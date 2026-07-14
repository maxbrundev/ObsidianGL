#pragma once

#define ONYX_BACKEND_OPENGL

#if defined(ONYX_BACKEND_OPENGL)
	#include "OnyxRendering/RHI/OpenGL/GLBackend.h"
#else
	#include "OnyxRendering/RHI/Software/SWBackend.h"
#endif

namespace OnyxRendering::RHI
{
#if defined(ONYX_BACKEND_OPENGL)
	using Backend = GLBackend;
#else
	using Backend = SWBackend;
#endif
}
