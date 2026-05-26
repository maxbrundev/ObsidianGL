#pragma once

#include "OnyxEngine/RHI/Backend.h"

#if defined(ONYX_BACKEND_OPENGL)
	#include "OnyxEngine/RHI/OpenGL/GLTextureHandle.h"
#else
	#include "OnyxEngine/RHI/Software/SWTextureHandle.h"
#endif

namespace OnyxEngine::RHI
{
#if defined(ONYX_BACKEND_OPENGL)
	using TextureHandle = GLTextureHandle;
#else
	using TextureHandle = SWTextureHandle;
#endif
}
