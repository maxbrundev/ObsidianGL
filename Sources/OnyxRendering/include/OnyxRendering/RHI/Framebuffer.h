#pragma once

#include "OnyxRendering/RHI/Backend.h"

#if defined(ONYX_BACKEND_OPENGL)
	#include "OnyxRendering/RHI/OpenGL/GLFramebuffer.h"
#else
	#include "OnyxRendering/RHI/Software/SWFramebuffer.h"
#endif

namespace OnyxRendering::RHI
{
#if defined(ONYX_BACKEND_OPENGL)
	using Framebuffer = GLFramebuffer;
#else
	using Framebuffer = SWFramebuffer;
#endif
}
