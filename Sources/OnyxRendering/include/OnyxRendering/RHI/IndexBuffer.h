#pragma once

#include "OnyxRendering/RHI/Backend.h"

#if defined(ONYX_BACKEND_OPENGL)
	#include "OnyxRendering/RHI/OpenGL/GLIndexBuffer.h"
#else
	#include "OnyxRendering/RHI/Software/SWIndexBuffer.h"
#endif

namespace OnyxRendering::RHI
{
#if defined(ONYX_BACKEND_OPENGL)
	using IndexBuffer = GLIndexBuffer;
#else
	using IndexBuffer = SWIndexBuffer;
#endif
}
