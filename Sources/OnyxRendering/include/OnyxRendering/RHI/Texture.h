#pragma once

#include "OnyxRendering/RHI/Backend.h"

#if defined(ONYX_BACKEND_OPENGL)
	#include "OnyxRendering/RHI/OpenGL/GLTexture.h"
#else
	#include "OnyxRendering/RHI/Software/SWTexture.h"
#endif

namespace OnyxRendering::RHI
{
#if defined(ONYX_BACKEND_OPENGL)
	using Texture = GLTexture;
#else
	using Texture = SWTexture;
#endif
}
