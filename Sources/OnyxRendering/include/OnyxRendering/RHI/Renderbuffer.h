#pragma once

#include "OnyxRendering/RHI/Backend.h"

#if defined(ONYX_BACKEND_OPENGL)
	#include "OnyxRendering/RHI/OpenGL/GLRenderbuffer.h"
#else
	#include "OnyxRendering/RHI/Software/SWRenderbuffer.h"
#endif

namespace OnyxRendering::RHI
{
#if defined(ONYX_BACKEND_OPENGL)
	using Renderbuffer = GLRenderbuffer;
#else
	using Renderbuffer = SWRenderbuffer;
#endif
}
