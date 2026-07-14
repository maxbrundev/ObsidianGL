#pragma once

#include "OnyxRendering/RHI/Backend.h"

#if defined(ONYX_BACKEND_OPENGL)
	#include "OnyxRendering/RHI/OpenGL/GLBuffer.h"
#else
	#include "OnyxRendering/RHI/Software/SWBuffer.h"
#endif

namespace OnyxRendering::RHI
{
#if defined(ONYX_BACKEND_OPENGL)
	using Buffer = GLBuffer;
#else
	using Buffer = SWBuffer;
#endif
}
