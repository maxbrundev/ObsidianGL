#pragma once

#include "OnyxEngine/RHI/Backend.h"

#if defined(ONYX_BACKEND_OPENGL)
	#include "OnyxEngine/RHI/OpenGL/GLFramebuffer.h"
#else
	#include "OnyxEngine/RHI/Software/SWFramebuffer.h"
#endif

namespace OnyxEngine::RHI
{
#if defined(ONYX_BACKEND_OPENGL)
	using Framebuffer = GLFramebuffer;
#else
	using Framebuffer = SWFramebuffer;
#endif
}
