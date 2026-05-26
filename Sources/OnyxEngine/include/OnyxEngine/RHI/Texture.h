#pragma once

#include "OnyxEngine/RHI/Backend.h"

#if defined(ONYX_BACKEND_OPENGL)
	#include "OnyxEngine/RHI/OpenGL/GLTexture.h"
#else
	#include "OnyxEngine/RHI/Software/SWTexture.h"
#endif

namespace OnyxEngine::RHI
{
#if defined(ONYX_BACKEND_OPENGL)
	using Texture = GLTexture;
#else
	using Texture = SWTexture;
#endif
}
