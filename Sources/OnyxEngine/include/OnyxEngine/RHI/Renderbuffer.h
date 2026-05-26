#pragma once

#include "OnyxEngine/RHI/Backend.h"

#if defined(ONYX_BACKEND_OPENGL)
	#include "OnyxEngine/RHI/OpenGL/GLRenderbuffer.h"
#else
	#include "OnyxEngine/RHI/Software/SWRenderbuffer.h"
#endif

namespace OnyxEngine::RHI
{
#if defined(ONYX_BACKEND_OPENGL)
	using Renderbuffer = GLRenderbuffer;
#else
	using Renderbuffer = SWRenderbuffer;
#endif
}
